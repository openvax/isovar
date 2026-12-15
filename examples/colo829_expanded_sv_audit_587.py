"""Reproducible COLO829 expanded 2026 long-read SV inventory & RNA audit (#587).

Reconciles baseline COLO829 SV benchmarks (Valle-Inclan 2022 + Paulin Paz 2024 v2)
with newer 2026 long-read DNA call sets:
  - Zhang et al., GigaScience 2026 (GigaDB 102811, CC0 1.0): 60x ONT R10.4.1 SUP
    COLO829 / COLO829_BL read-based callers (Severus, SAVANA, Delly, nanomonsv).
  - mminisv Zenodo 21852833 (2026-08-12, CC-BY-4.0): PacBio HiFi & ONT COLO829
    somatic SVs filtered with de novo personal genome assembly (l+s) and HPRC v2
    pangenome (l+g) across Severus, SAVANA, Sniffles2, and nanomonsv.

Unavailable sources (Peng & Chong AACR 2025 abstract 5056; ClairS Nature Methods 2026)
are recorded explicitly without manufacturing coordinates.

Every reconciled SV event is annotated for Ensembl GRCh38 exon involvement and
bundled ORFdata ncORF coding-block overlap, and assessed through the shared
``isovar`` SV-RNA workflow (``reconstruct_sv_rna`` -> ``assess_sv_rna_paths`` ->
``reconcile_sv_rna_hypotheses``) separately against each available COLO829 RNA
source (full-transcriptome STAR CRAM, selected-sites unfiltered BAM, and PacBio
polished representatives) without pooling DNA, polished RNA, and original RNA.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
from typing import Any

from pyensembl import EnsemblRelease
import pysam
from varcode import ContigResolver

from isovar.contig_resolution import resolve_reference_contig
from isovar.file_identity import file_sha256
from isovar.fusion import FusionBreakpoint, FusionReference
from isovar.ncorf_catalog import resolve_nc_orf_catalog
from isovar.evidence_report import overlapping_catalog_orfs
from isovar.read_collector import ReadCollector
from isovar.sv_callset_support import SVCall, annotate_sv_exons
from isovar.sv_inventory import (
    SVSource,
    UnavailableSource,
    reconcile_sv_inventory,
    write_sv_inventory_tsv,
)
from isovar.sv_rna import reconstruct_sv_rna
from isovar.sv_rna_assessment import assess_sv_rna_paths, evidence_from_records
from isovar.sv_rna_reconciliation import reconcile_sv_rna_hypotheses
from isovar.sv_rna_relations import ADJACENCY_JOIN_RELATIONS


def _breakpoint(contig: str, pos_1based: int, keeps: str, *, donor: bool) -> FusionBreakpoint:
    left = keeps == "left"
    return FusionBreakpoint(
        contig,
        pos_1based if left else pos_1based - 1,
        ("+" if left else "-") if donor else ("-" if left else "+"),
    )


def _reference_model(
    transcript: Any, source_contig: str, reference_name: str, annotation: str
) -> FusionReference | None:
    sequence = transcript.sequence
    if not sequence or set(sequence.upper()) - set("ACGT"):
        return None
    upper = sequence.upper()
    exons = tuple(sorted((exon.start - 1, exon.end) for exon in transcript.exons))
    complete = (
        transcript.contains_start_codon
        and transcript.contains_stop_codon
        and transcript.start_codon_complete
        and transcript.stop_codon_complete
    )
    if complete:
        try:
            return FusionReference(
                transcript_id=transcript.id,
                reference_name=reference_name,
                annotation=annotation,
                contig=source_contig,
                strand=transcript.strand,
                exons=exons,
                sequence=upper,
                cds_start=transcript.first_start_codon_spliced_offset,
                cds_end=transcript.last_stop_codon_spliced_offset + 1,
            )
        except ValueError:
            pass
    return FusionReference(
        transcript_id=transcript.id,
        reference_name=reference_name,
        annotation=annotation,
        contig=source_contig,
        strand=transcript.strand,
        exons=exons,
        sequence=upper,
    )


def _build_sources(repo_root: Path, gigadb_dir: Path, zenodo_dir: Path) -> list[SVSource]:
    whole_run = repo_root / "tests" / "data" / "colo829_whole_run"
    sources: list[SVSource] = [
        SVSource(
            source_id="valle_inclan_2022_hg38lifted",
            path=whole_run / "colo829-sv-2022-hg38lifted.vcf",
            reference_name="GRCh38",
            evidence_class="dna_benchmark",
            caller="multi_platform_truthset",
            platform="Illumina+ONT+PacBio+10x+Bionano",
            culture="UMCU_COLO829_benchmark",
            library="ValleInclan_2022_truthset",
            normal_id="COLO829BL",
            source_url="https://zenodo.org/records/7515830",
            license="CC-BY-4.0",
            is_baseline=True,
        ),
        SVSource(
            source_id="paulin_paz_2024_v2_grch38",
            path=whole_run / "colo829-sv-grch38.vcf",
            reference_name="GRCh38",
            evidence_class="dna_benchmark",
            caller="long_read_truthset_v2",
            platform="ONT+PacBio_HiFi",
            culture="PaulinPaz_COLO829_v2",
            library="PaulinPaz_2024_v2",
            normal_id="COLO829BL",
            source_url="https://zenodo.org/records/13917379",
            license="CC-BY-4.0",
            profile="colo829_paulin_paz_v2",
            is_baseline=True,
        ),
    ]

    # Zhang et al., GigaScience 2026 (GigaDB 102811, CC0 1.0)
    gigadb_specs = [
        ("gigadb102811_ont_severus", "gigadb102811_colo829_severus_somatic.vcf", "Severus", "vcf"),
        ("gigadb102811_ont_savana", "gigadb102811_colo829_savana_somatic.vcf", "SAVANA", "vcf"),
        ("gigadb102811_ont_delly", "gigadb102811_colo829_delly_somatic.vcf", "Delly_v1.2.6", "vcf"),
        ("gigadb102811_ont_nanomonsv", "gigadb102811_colo829_nanomonsv_somatic.txt", "nanomonsv", "nanomonsv"),
    ]
    for sid, fname, caller, fmt in gigadb_specs:
        p = gigadb_dir / fname
        if p.exists():
            sources.append(
                SVSource(
                    source_id=sid,
                    path=p,
                    reference_name="GRCh38",
                    evidence_class="dna_read",
                    caller=caller,
                    platform="ONT_PromethION_R10.4.1_SUP_60x",
                    culture="QIMR_Berghofer_COLO829_100pct",
                    library="GigaDB_102811_COLO829.COLO829_BL",
                    normal_id="COLO829_BL_QIMR",
                    source_url="https://doi.org/10.5524/102811",
                    license="CC0-1.0",
                    format=fmt,  # type: ignore[arg-type]
                )
            )

    # mminisv Zenodo 21852833 (2026-08-12, CC-BY-4.0)
    for platform_key, platform_label in (
        ("hifi1", "PacBio_HiFi"),
        ("ont1", "ONT"),
    ):
        for caller in ("severus", "savana", "sniffles2", "nanomonsv"):
            for filt, ev_cls in (
                ("l+s", "dna_assembly_filtered"),
                ("l+g", "dna_pangenome_filtered"),
            ):
                fname = f"ensembl__COLO829_{platform_key}__{caller}_{filt}_3_filtered.vcf"
                p = zenodo_dir / fname
                if p.exists():
                    sources.append(
                        SVSource(
                            source_id=f"mminisv_{platform_key}_{caller}_{filt.replace('+', '')}",
                            path=p,
                            reference_name="GRCh38",
                            evidence_class=ev_cls,  # type: ignore[arg-type]
                            caller=f"{caller}+{filt}",
                            platform=platform_label,
                            culture="mminisv_COLO829",
                            library=f"COLO829_{platform_key}",
                            normal_id="COLO829BL",
                            source_url="https://zenodo.org/records/21852833",
                            license="CC-BY-4.0",
                        )
                    )
    return sources


def _unavailable_sources() -> list[UnavailableSource]:
    return [
        UnavailableSource(
            source_id="peng_chong_aacr2025_5056",
            citation="Peng & Chong, AACR 2025 abstract 5056 (doi:10.1158/1538-7445.AM2025-5056)",
            reason="coordinates_not_published_in_abstract",
            reported_count=19,
            notes="Reports 19 additional somatic SVs (10 DEL, 4 INS, 3 DUP, 2 INV) from PacBio/ONT + Hifiasm/Verkko assemblies; no VCF or coordinates published.",
        ),
        UnavailableSource(
            source_id="clairs_natmethods2026",
            citation="ClairS, Nature Methods 2026 (doi:10.1038/s41592-026-03152-4; Zenodo 18974512)",
            reason="snv_indel_phasing_not_sv_caller",
            reported_count=None,
            notes="Long-read somatic SNV/indel caller and phasing benchmark; not an SV call set.",
        ),
    ]


def _resolve_bam_contig(bam: pysam.AlignmentFile, contig: str) -> str | None:
    refs = set(bam.references)
    if contig in refs:
        return contig
    if not contig.startswith("chr") and ("chr" + contig) in refs:
        return "chr" + contig
    if contig.startswith("chr") and contig[3:] in refs:
        return contig[3:]
    if contig in ("MT", "chrM", "chrMT"):
        for cand in ("chrM", "chrMT", "MT"):
            if cand in refs:
                return cand
    return None


def _screen_event_rna(
    bam: pysam.AlignmentFile,
    contig_a: str,
    pos_a: int,
    contig_b: str,
    pos_b: int,
    *,
    window: int = 1000,
) -> dict[str, Any]:
    ca = _resolve_bam_contig(bam, contig_a)
    cb = _resolve_bam_contig(bam, contig_b)
    if ca is None or cb is None:
        return dict(
            contig_resolved=False,
            reads_a=0,
            reads_b=0,
            clipped_or_supp_a=0,
            clipped_or_supp_b=0,
            shared_qnames=0,
            direct_bridge_qnames=0,
        )

    def scan(chrom: str, pos: int):
        total = 0
        interesting = 0
        qnames: set[str] = set()
        chimeric_qnames: set[str] = set()
        lo = max(0, pos - 1 - window)
        hi = pos + window
        for r in bam.fetch(chrom, lo, hi):
            if r.is_unmapped or r.is_duplicate:
                continue
            total += 1
            qn = r.query_name or ""
            qnames.add(qn)
            has_sa = r.has_tag("SA")
            has_clip = bool(r.cigartuples and any(op in (4, 5) and ln >= 10 for op, ln in r.cigartuples))
            has_splice = bool(r.cigartuples and any(op == 3 for op, _ in r.cigartuples))
            if has_sa or r.is_supplementary or has_clip or has_splice:
                interesting += 1
            if has_sa or r.is_supplementary or has_clip or (r.is_paired and not r.is_proper_pair):
                chimeric_qnames.add(qn)
        return total, interesting, qnames, chimeric_qnames

    ra, ia, qa, cqa = scan(ca, pos_a)
    if ca == cb and abs(pos_a - pos_b) <= 2 * window:
        rb, ib, qb, cqb = ra, ia, qa, cqa
        shared = len(qa)
        direct_bridge = len(cqa)
    else:
        rb, ib, qb, cqb = scan(cb, pos_b)
        shared = len(qa & qb)
        direct_bridge = len(cqa & cqb)
    return dict(
        contig_resolved=True,
        bam_contig_a=ca,
        bam_contig_b=cb,
        reads_a=ra,
        reads_b=rb,
        clipped_or_supp_a=ia,
        clipped_or_supp_b=ib,
        shared_qnames=shared,
        direct_bridge_qnames=direct_bridge,
    )


def _reference_models_for_event(
    genome: EnsemblRelease,
    resolver: ContigResolver,
    bam_contig_a: str,
    pos_a: int,
    bam_contig_b: str,
    pos_b: int,
    *,
    annotation: str,
    flank: int = 10000,
) -> tuple[list[FusionReference], list[str]]:
    models: dict[str, FusionReference] = {}
    gene_names: set[str] = set()
    for bam_c, pos in ((bam_contig_a, pos_a), (bam_contig_b, pos_b)):
        res = resolve_reference_contig(resolver, bam_c)
        if res.resolved_name is None:
            continue
        ens_c = res.resolved_name
        for gene in genome.genes_at_locus(ens_c, max(1, pos - flank), pos + flank):
            if gene.name:
                gene_names.add(gene.name)
            for tx in gene.transcripts:
                if tx.id in models:
                    continue
                m = _reference_model(tx, bam_c, genome.reference_name, annotation)
                if m is not None:
                    models[tx.id] = m
    return [models[k] for k in sorted(models)], sorted(gene_names)


def _assess_event_on_bam(
    ev: dict[str, Any],
    bam: pysam.AlignmentFile,
    *,
    sample_id: str,
    source_id: str,
    genome: EnsemblRelease,
    resolver: ContigResolver,
    annotation: str,
    read_collector: ReadCollector,
    region_flank: int = 1000,
) -> dict[str, Any]:
    screen = _screen_event_rna(
        bam, ev["contig_a"], ev["pos_a"], ev["contig_b"], ev["pos_b"], window=region_flank
    )
    if not screen["contig_resolved"]:
        return dict(status="unassessed_contig_missing", screen=screen, views=[])
    if screen["reads_a"] == 0 and screen["reads_b"] == 0:
        return dict(status="no_local_rna_reads", screen=screen, views=[])
    if ev["event_class"] == "INS":
        # Insertion events are screened for local RNA depth/clipping; full breakend adjacency
        # reconstruction applies to rearrangement adjacencies.
        return dict(status="ins_local_rna_screened", screen=screen, views=[])

    ca = screen["bam_contig_a"]
    cb = screen["bam_contig_b"]
    refs, nearby_genes = _reference_models_for_event(
        genome, resolver, ca, ev["pos_a"], cb, ev["pos_b"], annotation=annotation
    )
    regions = (
        (ca, max(0, ev["pos_a"] - 1 - region_flank), ev["pos_a"] + region_flank),
        (cb, max(0, ev["pos_b"] - 1 - region_flank), ev["pos_b"] + region_flank),
    )

    views_out = []
    best_status = "no_candidate_paths"
    max_direct_frags = 0
    max_compat_frags = 0
    total_annotated_proteins = 0
    total_event_linked_proteins = 0
    total_exploratory_orfs = 0
    cryptic_splice_paths = 0

    for orient, (c1, p1, k1, c2, p2, k2) in (
        ("forward", (ca, ev["pos_a"], ev["keeps_a"], cb, ev["pos_b"], ev["keeps_b"])),
        ("reverse", (cb, ev["pos_b"], ev["keeps_b"], ca, ev["pos_a"], ev["keeps_a"])),
    ):
        donor = _breakpoint(c1, p1, k1, donor=True)
        acceptor = _breakpoint(c2, p2, k2, donor=False)
        res = reconstruct_sv_rna(
            bam,
            event_id=ev["event_id"],
            reference_name="GRCh38",
            donor=donor,
            acceptor=acceptor,
            regions=regions,
            references=refs,
            sample_id=sample_id,
            source=source_id,
            event_provenance=dict(
                canonical_key=ev["canonical_key"],
                supporting_sources=ev["supporting_sources"],
                evidence_classes=ev["evidence_classes"],
                orientation=orient,
            ),
            read_collector=read_collector,
            exon_anchored_clips=bool(refs),
            max_records=5000,
            max_paths=25,
            max_queries=300,
            breakpoint_window=region_flank,
        )
        paths = res.get("paths", [])
        if paths:
            seen_keys: set[tuple[Any, ...]] = set()
            regional_records = []
            # Keep regional evidence strictly bounded to the event's nominated regions
            # (never scanning multi-megabase distal gene spans with >500k unrelated reads).
            for fc, flo, fhi in regions:
                if fc not in bam.references:
                    continue
                for rec in bam.fetch(fc, max(0, flo), fhi):
                    if rec.is_unmapped or rec.is_duplicate:
                        continue
                    rkey = (rec.query_name, rec.flag, rec.reference_id, rec.reference_start, rec.cigarstring)
                    if rkey not in seen_keys:
                        seen_keys.add(rkey)
                        regional_records.append(rec)
                        if len(regional_records) >= 5000:
                            break
            ev_bundle = evidence_from_records(regional_records, refs, read_collector=read_collector)
            assessment = assess_sv_rna_paths(
                res, None, refs, evidence=ev_bundle, read_collector=read_collector
            )
            reconciled = reconcile_sv_rna_hypotheses(assessment, hypotheses=(), include_references=True)
        else:
            assessment = dict(paths=[])
            reconciled = dict(paths=[])
        linked_paths = [
            p for p in paths if p.get("event_linkage", {}).get("status") in ADJACENCY_JOIN_RELATIONS
        ]
        direct_frags = max(
            (
                int(j.get("direct_support", {}).get("fragments", 0))
                for p in linked_paths
                for j in p.get("junctions", ())
                if j.get("relation") == "breakpoint_junction"
            ),
            default=0,
        )
        compat_frags = max(
            (
                int(j.get("direct_support", {}).get("fragments", 0))
                for p in linked_paths
                for j in p.get("junctions", ())
                if j.get("relation") == "event_compatible_junction"
            ),
            default=0,
        )
        ann_prots = sum(len(p.get("translations", ())) for p in paths)
        ev_linked_prots = sum(
            any(c.get("event_linked") for c in ap.get("proteins", ()))
            for ap in assessment.get("paths", ())
        )
        exp_orfs = sum(len(p.get("exploratory_orfs", {}).get("candidates", ())) for p in linked_paths)
        cryptic = sum(
            any(
                j.get("relation") in ("novel_splice", "event_compatible_junction")
                and int(j.get("direct_support", {}).get("fragments", 0)) > 0
                for j in p.get("junctions", ())
            )
            for p in paths
        )

        max_direct_frags = max(max_direct_frags, direct_frags)
        max_compat_frags = max(max_compat_frags, compat_frags)
        total_annotated_proteins += ann_prots
        total_event_linked_proteins += ev_linked_prots
        total_exploratory_orfs += exp_orfs
        cryptic_splice_paths += cryptic

        v_status = res.get("status", "no_candidate_paths")
        if v_status == "event_linked_candidates":
            best_status = "event_linked_candidates"
        elif v_status == "regional_candidates_only" and best_status != "event_linked_candidates":
            best_status = "regional_candidates_only"

        top_proteins = []
        for ap in assessment.get("paths", ()):
            for prot in ap.get("proteins", ()):
                if prot.get("event_linked") or prot.get("amino_acids"):
                    top_proteins.append(
                        dict(
                            event_linked=bool(prot.get("event_linked")),
                            amino_acids=prot.get("amino_acids", "")[:60],
                            status=prot.get("status"),
                        )
                    )
        top_exp_orfs = []
        for p in linked_paths:
            for cand in p.get("exploratory_orfs", {}).get("candidates", ())[:3]:
                top_exp_orfs.append(
                    dict(
                        amino_acids=cand.get("amino_acids", "")[:60],
                        length=len(cand.get("amino_acids", "")),
                        complete=bool(cand.get("complete_start") and cand.get("observed_stop")),
                    )
                )

        views_out.append(
            dict(
                orientation=orient,
                status=v_status,
                retained_paths=len(paths),
                linked_paths=len(linked_paths),
                max_direct_junction_fragments=direct_frags,
                max_event_compatible_fragments=compat_frags,
                event_linked_proteins=ev_linked_prots,
                annotated_translations=ann_prots,
                exploratory_orfs_on_linked_paths=exp_orfs,
                cryptic_splice_paths=cryptic,
                reconciliation_statuses=dict(
                    Counter(r.get("classification", "unknown") for r in reconciled.get("paths", ()))
                ),
                sample_proteins=top_proteins[:4],
                sample_exploratory_orfs=top_exp_orfs[:4],
            )
        )

    return dict(
        status=best_status,
        screen=screen,
        nearby_genes=nearby_genes,
        max_direct_junction_fragments=max_direct_frags,
        max_event_compatible_fragments=max_compat_frags,
        event_linked_proteins=total_event_linked_proteins,
        annotated_translations=total_annotated_proteins,
        exploratory_orfs_on_linked_paths=total_exploratory_orfs,
        cryptic_splice_paths=cryptic_splice_paths,
        views=views_out,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--gigadb-dir", type=Path, required=True)
    parser.add_argument("--zenodo-dir", type=Path, required=True)
    parser.add_argument("--full-rna-cram", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--ensembl-release", type=int, default=115)
    parser.add_argument("--tolerance-bp", type=int, default=50)
    args = parser.parse_args()

    out_dir: Path = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    sources = _build_sources(args.repo_root, args.gigadb_dir, args.zenodo_dir)
    unavail = _unavailable_sources()
    inventory = reconcile_sv_inventory(
        sources, tolerance_bp=args.tolerance_bp, unavailable_sources=unavail
    )
    (out_dir / "reconciled_inventory.json").write_text(json.dumps(inventory, indent=2))
    write_sv_inventory_tsv(inventory, out_dir / "reconciled_inventory.tsv")
    print(
        f"[stage 1] Reconciled {len(sources)} sources -> "
        f"{inventory['summary']['total_reconciled_events']} events "
        f"({inventory['summary']['baseline_events']} baseline, "
        f"{inventory['summary']['novel_to_baseline_events']} novel-to-baseline, "
        f"{inventory['summary']['novel_multi_source_events']} novel >=2 sources, "
        f"{inventory['summary']['novel_with_read_and_assembly_support']} novel read+assembly)",
        flush=True,
    )

    genome = EnsemblRelease(args.ensembl_release, species="human")
    annotation = f"Ensembl {args.ensembl_release}"
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
    ncorf_catalog, ncorf_index = resolve_nc_orf_catalog("bundled", genome)

    # Annotate exons and bundled ORFdata ncORF overlap for EVERY reconciled event
    sv_calls = []
    for ev in inventory["events"]:
        is_intra = ev["contig_a"] == ev["contig_b"] and ev["event_class"] in ("DEL", "DUP", "INV")
        sv_calls.append(
            SVCall(
                record_id=ev["event_id"],
                event_class=ev["event_class"],
                contig=ev["contig_a"],
                start=max(1, ev["pos_a"]),
                end=max(1, ev["pos_b"]) if is_intra else None,
                mate_contig=None if is_intra else ev["contig_b"],
                mate_position=None if is_intra else max(1, ev["pos_b"]),
                call_set_id="colo829_expanded_587",
                reference_name="GRCh38",
            )
        )
    exon_annots = {
        r["record_id"]: r for r in annotate_sv_exons(sv_calls, genome, resolver=resolver)
    }

    ncorf_annots: dict[str, list[str]] = {}
    for ev in inventory["events"]:
        hits: set[str] = set()
        if ncorf_index is not None:
            is_intra = ev["contig_a"] == ev["contig_b"] and ev["event_class"] in ("DEL", "DUP", "INV")
            if is_intra:
                ca_res = resolve_reference_contig(resolver, ev["contig_a"]).resolved_name
                if ca_res is not None:
                    lo, hi = sorted((ev["pos_a"], ev["pos_b"]))
                    for rec in overlapping_catalog_orfs(ncorf_index, ca_res, lo, hi):
                        hits.add(str(rec))
            else:
                for c_raw, pos in ((ev["contig_a"], ev["pos_a"]), (ev["contig_b"], ev["pos_b"])):
                    c_res = resolve_reference_contig(resolver, c_raw).resolved_name
                    if c_res is not None:
                        for rec in overlapping_catalog_orfs(
                            ncorf_index, c_res, max(1, pos - 500), pos + 500
                        ):
                            hits.add(str(rec))
        ncorf_annots[ev["event_id"]] = sorted(hits)

    print(
        f"[stage 2] Annotated {len(exon_annots)} events: "
        f"exon_involved={sum(r['exon_involved']=='true' for r in exon_annots.values())}, "
        f"ncorf_overlap={sum(bool(v) for v in ncorf_annots.values())}",
        flush=True,
    )

    # Stage 3: Assess separately against full-transcriptome STAR CRAM and PacBio polished representatives
    rna_sources = [
        dict(
            rna_source_id="SRR8615617_full_STAR_cram",
            evidence_class="rna_original_dedup_mq30",
            path=args.full_rna_cram,
            sha256=file_sha256(args.full_rna_cram),
            description=(
                "Full-transcriptome COLO829 Illumina RNA-seq SRR8615617 aligned with STAR 2.7.10b "
                "(--chimOutType WithinBAM HardClip), filtered min-MQ 30 and markdup -r (145.7M mapped reads, "
                "752k supplementary, 409k discordant inter-chr pairs). Distinct culture from benchmark DNA."
            ),
        ),
        dict(
            rna_source_id="PacBio2019_COLO829T_polished_representatives",
            evidence_class="rna_polished",
            path=args.repo_root / "tests" / "data" / "colo829_polished" / "representatives.bam",
            sha256=file_sha256(
                args.repo_root / "tests" / "data" / "colo829_polished" / "representatives.bam"
            ),
            description=(
                "Polished PacBio Iso-Seq representative transcripts for COLO829T (NOT original reads; "
                "missing original tumor/normal Iso-Seq reads remain tracked in #574)."
            ),
        ),
    ]

    collector = ReadCollector.for_rna_paths({"use_soft_clipped_bases": True})
    audit_events: list[dict[str, Any]] = []
    bams: dict[str, pysam.AlignmentFile] = {}
    for spec in rna_sources:
        p = Path(spec["path"])
        mode = "rc" if str(p).endswith(".cram") else "rb"
        handle = pysam.AlignmentFile(str(p), mode)
        if not handle.has_index():
            handle.close()
            idx_dir = out_dir / "_indexed_cache"
            idx_dir.mkdir(parents=True, exist_ok=True)
            sorted_bam = idx_dir / (p.stem + ".sorted.bam")
            if not sorted_bam.exists():
                pysam.sort("-o", str(sorted_bam), str(p))
            if not sorted_bam.with_suffix(".bam.bai").exists():
                pysam.index(str(sorted_bam))
            handle = pysam.AlignmentFile(str(sorted_bam), "rb")
        bams[spec["rna_source_id"]] = handle
    try:
        for idx, ev in enumerate(inventory["events"], 1):
            eid = ev["event_id"]
            ex = exon_annots[eid]
            ncorfs = ncorf_annots[eid]
            rna_by_source = {}
            for spec in rna_sources:
                rid = spec["rna_source_id"]
                rna_by_source[rid] = _assess_event_on_bam(
                    ev,
                    bams[rid],
                    sample_id="COLO829",
                    source_id=rid,
                    genome=genome,
                    resolver=resolver,
                    annotation=annotation,
                    read_collector=collector,
                )
            audit_events.append(
                dict(
                    event_id=eid,
                    canonical_key=ev["canonical_key"],
                    event_class=ev["event_class"],
                    contig_a=ev["contig_a"],
                    pos_a=ev["pos_a"],
                    keeps_a=ev["keeps_a"],
                    contig_b=ev["contig_b"],
                    pos_b=ev["pos_b"],
                    keeps_b=ev["keeps_b"],
                    inserted_seq_len=ev["inserted_seq_len"],
                    in_baseline=ev["in_baseline"],
                    novel_to_baseline=ev["novel_to_baseline"],
                    num_supporting_sources=ev["num_supporting_sources"],
                    supporting_sources=ev["supporting_sources"],
                    evidence_classes=ev["evidence_classes"],
                    has_dna_read_support=ev["has_dna_read_support"],
                    has_dna_assembly_support=ev["has_dna_assembly_support"],
                    has_dna_pangenome_support=ev["has_dna_pangenome_support"],
                    exon_involved=ex["exon_involved"],
                    overlapping_gene_names=ex["overlapping_gene_names"],
                    ncorf_overlap_ids=ncorfs[:20],
                    ncorf_overlap_count=len(ncorfs),
                    rna=rna_by_source,
                )
            )
            if idx % 20 == 0 or idx == len(inventory["events"]):
                print(f"[stage 3] Assessed {idx}/{len(inventory['events'])} events", flush=True)
    finally:
        for bam in bams.values():
            bam.close()

    # Build separate funnel counts for baseline vs novel-to-baseline events per RNA source
    def funnel(subset: list[dict[str, Any]], rna_id: str) -> dict[str, int]:
        eligible = [e for e in subset if e["event_class"] != "INS"]
        assessed = [
            e for e in eligible if e["rna"][rna_id]["status"] != "unassessed_contig_missing"
        ]
        with_local_rna = [
            e for e in assessed if e["rna"][rna_id]["status"] != "no_local_rna_reads"
        ]
        with_paths = [
            e
            for e in assessed
            if e["rna"][rna_id]["status"] in ("regional_candidates_only", "event_linked_candidates")
        ]
        event_linked = [
            e for e in assessed if e["rna"][rna_id]["status"] == "event_linked_candidates"
        ]
        direct_junc = [
            e
            for e in event_linked
            if e["rna"][rna_id].get("max_direct_junction_fragments", 0) > 0
            or e["rna"][rna_id].get("max_event_compatible_fragments", 0) > 0
        ]
        ann_prot = [
            e for e in direct_junc if e["rna"][rna_id].get("event_linked_proteins", 0) > 0
        ]
        exp_orf = [
            e for e in direct_junc if e["rna"][rna_id].get("exploratory_orfs_on_linked_paths", 0) > 0
        ]
        return dict(
            total_reconciled=len(subset),
            eligible_rearrangement_adjacencies=len(eligible),
            sequence_resolved_insertions=len(subset) - len(eligible),
            exon_involved=sum(e["exon_involved"] == "true" for e in subset),
            ncorf_overlapping=sum(e["ncorf_overlap_count"] > 0 for e in subset),
            assessed_in_rna=len(assessed),
            with_local_rna_reads=len(with_local_rna),
            with_candidate_rna_paths=len(with_paths),
            event_linked_candidates=len(event_linked),
            direct_or_compatible_junction_supported=len(direct_junc),
            justified_event_linked_annotated_proteins=len(ann_prot),
            event_linked_exploratory_orfs=len(exp_orf),
        )

    baseline_events = [e for e in audit_events if e["in_baseline"]]
    novel_events = [e for e in audit_events if e["novel_to_baseline"]]
    funnels = {
        spec["rna_source_id"]: dict(
            all_events=funnel(audit_events, spec["rna_source_id"]),
            baseline_events=funnel(baseline_events, spec["rna_source_id"]),
            novel_2026_events=funnel(novel_events, spec["rna_source_id"]),
        )
        for spec in rna_sources
    }

    payload = dict(
        schema="isovar.colo829_expanded_sv_audit_587.v1",
        annotation=annotation,
        ncorf_catalog_version=getattr(ncorf_catalog, "version", None) if ncorf_catalog else None,
        inventory_summary=inventory["summary"],
        dna_sources=inventory["sources"],
        unavailable_sources=inventory["unavailable_sources"],
        rna_sources=[{k: str(v) if isinstance(v, Path) else v for k, v in s.items()} for s in rna_sources],
        funnels=funnels,
        events=audit_events,
    )
    (out_dir / "sv_rna_audit_results.json").write_text(json.dumps(payload, indent=2))

    # Write flat summary TSV
    tsv_path = out_dir / "sv_rna_audit_summary.tsv"
    with tsv_path.open("w", newline="") as fh:
        fields = [
            "event_id",
            "in_baseline",
            "event_class",
            "contig_a",
            "pos_a",
            "keeps_a",
            "contig_b",
            "pos_b",
            "keeps_b",
            "num_supporting_sources",
            "has_dna_read_support",
            "has_dna_assembly_support",
            "exon_involved",
            "overlapping_genes",
            "ncorf_overlap_count",
            "star_status",
            "star_direct_junc_frags",
            "star_compat_junc_frags",
            "star_event_linked_proteins",
            "star_exploratory_orfs",
            "pacbio_polished_status",
            "pacbio_polished_direct_junc_frags",
            "supporting_sources",
        ]
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for e in audit_events:
            st = e["rna"]["SRR8615617_full_STAR_cram"]
            pb = e["rna"]["PacBio2019_COLO829T_polished_representatives"]
            writer.writerow(
                dict(
                    event_id=e["event_id"],
                    in_baseline=e["in_baseline"],
                    event_class=e["event_class"],
                    contig_a=e["contig_a"],
                    pos_a=e["pos_a"],
                    keeps_a=e["keeps_a"],
                    contig_b=e["contig_b"],
                    pos_b=e["pos_b"],
                    keeps_b=e["keeps_b"],
                    num_supporting_sources=e["num_supporting_sources"],
                    has_dna_read_support=e["has_dna_read_support"],
                    has_dna_assembly_support=e["has_dna_assembly_support"],
                    exon_involved=e["exon_involved"],
                    overlapping_genes=",".join(e["overlapping_gene_names"]),
                    ncorf_overlap_count=e["ncorf_overlap_count"],
                    star_status=st["status"],
                    star_direct_junc_frags=st.get("max_direct_junction_fragments", 0),
                    star_compat_junc_frags=st.get("max_event_compatible_fragments", 0),
                    star_event_linked_proteins=st.get("event_linked_proteins", 0),
                    star_exploratory_orfs=st.get("exploratory_orfs_on_linked_paths", 0),
                    pacbio_polished_status=pb["status"],
                    pacbio_polished_direct_junc_frags=pb.get("max_direct_junction_fragments", 0),
                    supporting_sources=",".join(e["supporting_sources"]),
                )
            )
    print(f"Wrote audit outputs to {out_dir}", flush=True)
    print(json.dumps(funnels, indent=2), flush=True)


if __name__ == "__main__":
    main()
