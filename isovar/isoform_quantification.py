"""Salmon abundance estimates kept separate from original RNA witnesses."""

from collections import defaultdict
import csv
from math import isfinite
from pathlib import Path
import subprocess
from typing import Any

import pysam

from .file_identity import file_sha256 as digest
from .json_files import publish_json


def _coding_all_bases_observed(row, coding):
    observed = coding.get("all_bases_observed")
    if observed is not None:
        return bool(observed)
    coverage = row.get("coverage", ())
    return bool(coverage) and all(coverage[coding["query_start"]:coding["query_end"]])


def write_isoform_fastas(
    result,
    transcript_path,
    protein_path,
    *,
    include_unobserved=False,
    min_protein_length=1,
    min_supporting_fragments=1,
):
    """Export observed isoforms and complete encoded proteins with provenance headers.

    Unobserved reference models (``sequence_status == "not_observed"``) remain
    in the JSON result for competitive quantification and are omitted from
    ``transcript_path`` unless ``include_unobserved=True``. Partial observed
    sequences are not written to ``transcript_path``, but complete covered CDSs
    on them are exported to ``protein_path`` when they meet length and support
    thresholds.
    """
    if type(min_protein_length) is not int or min_protein_length < 1:
        raise ValueError("min_protein_length must be a positive integer")
    if type(min_supporting_fragments) is not int or min_supporting_fragments < 1:
        raise ValueError("min_supporting_fragments must be a positive integer")
    gene_names = {
        target["gene_id"]: target.get("gene_name") or target["gene_id"]
        for target in result.get("targets", ())
    }

    def _genes(row):
        return ",".join(gene_names.get(gid, gid) for gid in row.get("gene_ids", ())) or "none"

    with Path(transcript_path).open("w") as out:
        for row in result["isoforms"]:
            status = row.get("sequence_status", "unknown")
            if not include_unobserved and status == "not_observed":
                continue
            transcripts = ",".join(row.get("annotated_transcript_ids", ())) or "none"
            out.write(
                ">%s origin=%s genes=%s transcripts=%s status=%s supporting_fragments=%d unique_fragments=%d\n%s\n"
                % (
                    row["id"],
                    row["origin"],
                    _genes(row),
                    transcripts,
                    status,
                    row.get("supporting_fragments", 0),
                    row.get("unique_fragments", 0),
                    row["sequence"],
                )
            )
    with Path(protein_path).open("w") as out:
        for row in result["isoforms"] + result["partial_sequences"]:
            supporting = row.get("supporting_fragments", 0)
            if supporting < min_supporting_fragments:
                continue
            for i, coding in enumerate(row["coding"]):
                amino_acids = coding["amino_acids"]
                if (
                    coding["status"] == "complete_CDS"
                    and _coding_all_bases_observed(row, coding)
                    and len(amino_acids) >= min_protein_length
                ):
                    transcripts = ",".join(
                        coding.get("transcript_ids") or row.get("annotated_transcript_ids", ())
                    ) or "none"
                    out.write(
                        ">%s.protein%d origin=%s genes=%s transcripts=%s status=%s length=%d supporting_fragments=%d whole_cds_reads=%d\n%s\n"
                        % (
                            row["id"],
                            i + 1,
                            row["origin"],
                            _genes(row),
                            transcripts,
                            coding["status"],
                            len(amino_acids),
                            supporting,
                            len(coding.get("whole_cds_segments", ())),
                            amino_acids,
                        )
                    )


def _indistinguishable(result):
    """Group identical sequences or identical observed fragment compatibility."""
    rows = result["isoforms"]
    parents = {r["id"]: r["id"] for r in rows}

    def root(key):
        while parents[key] != key:
            key = parents[key]
        return key

    seen = {}
    for row in rows:
        cid = row["id"]
        signature = tuple(i for i, c in enumerate(result["support"]["equivalence_classes"])
                          if cid in c["isoform_ids"])
        keys = [("sequence", row["sequence"])]
        if signature:
            keys.append(("evidence", signature))
        for key in keys:
            if key in seen:
                parents[root(cid)] = root(seen[key])
            else:
                seen[key] = cid
    groups = defaultdict(list)
    for cid in parents:
        groups[root(cid)].append(cid)
    return sorted(sorted(ids) for ids in groups.values())


def add_isoform_abundances(result, quant_sf, *, provenance):
    """Attach supplied Salmon estimates in place, without copying read evidence.

    The caller must establish that the quantification used these exact candidate
    sequences among the complete declared competitors. ``quantify_antigen_isoforms``
    builds that input and records the commands/hashes automatically.
    """
    if result.get("schema") != "isovar.antigen_isoforms.v1" or not provenance:
        raise ValueError("A supported isoform result and quantification provenance are required")
    estimates = {}
    with Path(quant_sf).open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row["Name"]
            if name in estimates:
                raise ValueError("Repeated transcript in Salmon estimates: " + name)
            values = {key: float(row[key]) for key in ("Length", "EffectiveLength", "TPM", "NumReads")}
            if any(not isfinite(v) or v < 0 for v in values.values()) or values["Length"] <= 0:
                raise ValueError("Invalid Salmon estimate for " + name)
            estimates[name] = values
    rows = result["isoforms"]
    for row in rows:
        cid = row["id"]
        if cid not in estimates or estimates[cid]["Length"] != len(row["sequence"]):
            raise ValueError("Salmon input does not match reconstructed transcript " + cid)
    groups = _indistinguishable(result)
    genes = []
    for gene in sorted({gene for row in rows for gene in row["gene_ids"]}):
        members = [row for row in rows if gene in row["gene_ids"]]
        ids = {row["id"] for row in members}
        total = sum(estimates[cid]["TPM"] for cid in ids)
        ranked: list[dict[str, Any]] = sorted((dict(isoform_ids=[cid for cid in group if cid in ids],
                             tpm=sum(estimates[cid]["TPM"] for cid in group if cid in ids),
                             also_compatible_with_other_genes=any(cid not in ids for cid in group))
                         for group in groups if ids.intersection(group)), key=lambda g: (-g["tpm"], g["isoform_ids"]))
        for group in ranked:
            group["fraction"] = group["tpm"] / total if total else None
        top = ranked[0] if ranked and total else None
        supported = top is not None and any(row["unique_fragments"] for row in members
                                            if row["id"] in top["isoform_ids"])
        unresolved_paths = any(gene in row["gene_ids"] and not row["compatible_models"]
                               for row in result["partial_sequences"])
        unavailable = any(row["gene_id"] == gene for row in
                          result.get("target_selection", {}).get("unavailable_transcripts", []))
        # Paths stopped at a revisited placement are partial, though no budget was reached.
        searches = [row for row in result["discovery"].get("genes", [result["discovery"]])
                    if row.get("gene_id", gene) == gene]
        stopped = any("repeated_genomic_position" in row.get("limitations", ()) for row in searches)
        dominant = (top["isoform_ids"][0] if top is not None and supported and len(top["isoform_ids"]) == 1
                    and not top["also_compatible_with_other_genes"]
                    and all(row["gene_ids"] == [gene] for row in members if row["id"] in top["isoform_ids"])
                    and (len(ranked) == 1 or top["tpm"] > ranked[1]["tpm"])
                    and not result["discovery"]["truncated"] and not stopped and not unresolved_paths
                    and not unavailable else None)
        genes.append(dict(gene_id=gene, tpm=total, groups=ranked, dominant_isoform_id=dominant,
                          dominance="estimated" if dominant else "unresolved" if total else "not_observed",
                          isoform_fractions={cid: estimates[cid]["TPM"] / total if total else None
                                             for cid in sorted(ids)}))
    proteins: dict[str, dict[str, Any]] = defaultdict(
        lambda: dict(isoform_ids=[], tpm=0.0, estimated_fragments=0.0,
                     observed_coding_tpm=0.0, uncovered_reference_coding_tpm=0.0))
    ambiguous_coding = []
    for row in rows:
        products = {c["amino_acids"] for c in row["coding"] if c["status"] == "complete_CDS"}
        if len(products) != 1 or any(c["status"] != "complete_CDS" for c in row["coding"]):
            ambiguous_coding.append(row["id"])
            continue
        group = proteins[next(iter(products))]
        group["isoform_ids"].append(row["id"])
        group["tpm"] += estimates[row["id"]]["TPM"]
        group["estimated_fragments"] += estimates[row["id"]]["NumReads"]
        observed = all(_coding_all_bases_observed(row, c) for c in row["coding"])
        group["observed_coding_tpm" if observed else "uncovered_reference_coding_tpm"] += estimates[row["id"]]["TPM"]
    result["quantification"] = dict(
        method="Salmon", provenance=provenance, quant_sf_sha256=digest(quant_sf),
        normalization_scope="supplied_competitive_transcriptome", estimates={r["id"]: estimates[r["id"]] for r in rows},
        background_tpm=sum(value["TPM"] for cid, value in estimates.items() if cid not in {r["id"] for r in rows}),
        indistinguishable_groups=groups, genes=genes,
        proteins=[dict(amino_acids=protein, **row) for protein, row in sorted(proteins.items())],
        unresolved_coding_isoforms=ambiguous_coding,
        interpretation="Model-based RNA abundance; neither protein abundance nor antigen presentation")
    return result


def _augmented_transcriptome(result, source, destination):
    originals = {t["reference"]["transcript_id"]: t["reference"]["sequence"] for t in result["targets"]}
    found, seen = set(), set()
    with pysam.FastxFile(str(source)) as records, Path(destination).open("w") as out:
        for record in records:
            if record.name is None or record.sequence is None:
                raise ValueError("Malformed FASTA record in background transcriptome")
            name = record.name.split("|", 1)[0]  # GENCODE FASTA identity field.
            if name in seen or name.startswith("isovar_isoform_"):
                raise ValueError("Duplicate or reserved transcript ID: " + name)
            seen.add(name)
            if name in originals:
                if record.sequence.upper() != originals[name]:
                    raise ValueError("Background transcript sequence differs from selected annotation: " + name)
                found.add(name)
            else:
                out.write(">%s\n%s\n" % (name, record.sequence.upper()))
        if found != originals.keys():
            raise ValueError("Background transcriptome lacks selected annotation IDs: " + ", ".join(sorted(originals.keys() - found)))
        for row in result["isoforms"]:
            out.write(">%s\n%s\n" % (row["id"], row["sequence"]))


def quantify_antigen_isoforms(result, *, transcriptome, reads1, output_dir, reads2=None, salmon="salmon", threads=1):
    """Run installed Salmon on short reads and an augmented full transcriptome.

    The output directory must not exist. No software is installed and no data
    are downloaded. The supplied background must retain all competing genes;
    only exact target reference entries are replaced with the reconstructed set.
    """
    if type(threads) is not int or threads < 1:
        raise ValueError("threads must be a positive integer")
    if result.get("schema") != "isovar.antigen_isoforms.v1":
        raise ValueError("Unsupported isoform result schema")
    output = Path(output_dir).expanduser().resolve()
    inputs = {"transcriptome": Path(transcriptome).expanduser().resolve(),
              "reads1": Path(reads1).expanduser().resolve()}
    if reads2:
        inputs["reads2"] = Path(reads2).expanduser().resolve()
    for path in inputs.values():
        if not path.is_file():
            raise ValueError("Missing quantification input: " + str(path))
    try:
        version = subprocess.run([salmon, "--version"], check=True, capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError) as error:
        raise ValueError("A working Salmon installation is required: %s" % error) from error
    output.mkdir(parents=True, exist_ok=False)
    fasta = output / "transcripts.fa"
    _augmented_transcriptome(result, inputs["transcriptome"], fasta)
    index, quant = output / "index", output / "quant"
    commands = [[salmon, "index", "-t", str(fasta), "-i", str(index), "--keepDuplicates", "--no-clip", "-p", str(threads)],
                [salmon, "quant", "-i", str(index), "-l", "A", "-p", str(threads), "-o", str(quant)]]
    commands[1] += (["-1", str(inputs["reads1"]), "-2", str(inputs["reads2"])] if reads2 else
                    ["-r", str(inputs["reads1"])])
    provenance = dict(version=version, commands=commands, transcript_fasta_sha256=digest(fasta),
                      inputs={key: dict(path=str(path), sha256=digest(path)) for key, path in inputs.items()})
    publish_json(output / "inputs.json", provenance)
    for i, command in enumerate(commands):
        with (output / ("index.log" if i == 0 else "quant.log")).open("w") as log:
            try:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
            except (OSError, subprocess.CalledProcessError) as error:
                raise ValueError("Salmon failed; see %s" % log.name) from error
    add_isoform_abundances(result, quant / "quant.sf", provenance=provenance)
    publish_json(output / "isoforms.json", result)
    return result


def quantify_long_read_isoforms(
    result: dict[str, Any],
    *,
    library_counts=None,
    total_library_fragments: int | None = None,
    max_iterations: int = 200,
    tolerance: float = 1e-8,
    provenance: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Estimate long-read isoform RNA abundance via EM over equivalence classes (#1049).

    Resolves multi-isoform and shared-exon long-read fragment ambiguity across
    ``result["support"]["equivalence_classes"]`` using expectation-maximization
    without short-read fragment-length bias. Indistinguishable isoform groups
    remain unresolved, and partial-only fragments are reported separately
    rather than assigned to full isoforms.

    When ``total_library_fragments`` or ``library_counts`` (or embedded
    ``result["library_counts"]``) supplies a whole-library fragment denominator,
    reports whole-library ``transcript_tpm`` and ``peptide_tpm`` with
    ``normalization_scope="declared_library_fragments"``; otherwise reports
    within-panel estimates with ``normalization_scope="reconstructed_panel_only"``.

    Returns the updated ``result`` dict in place (``result["quantification"]``).
    """
    if result.get("schema") != "isovar.antigen_isoforms.v1":
        raise ValueError("Unsupported isoform result schema")
    if type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("max_iterations must be a positive integer")
    if (
        isinstance(tolerance, bool)
        or not isinstance(tolerance, (int, float))
        or float(tolerance) <= 0.0
    ):
        raise ValueError("tolerance must be a positive float")
    if total_library_fragments is not None and (
        type(total_library_fragments) is not int or total_library_fragments < 1
    ):
        raise ValueError("total_library_fragments must be a positive integer")

    denom: int | None = total_library_fragments
    denom_source = "explicit_total_library_fragments" if denom is not None else None
    if denom is None and library_counts is not None:
        aligned = getattr(library_counts, "aligned_fragments", None)
        if isinstance(aligned, int) and aligned > 0:
            denom = aligned
            denom_source = "library_counts.aligned_fragments"
    if denom is None and isinstance(result.get("library_counts"), dict):
        embedded = result["library_counts"].get("aligned_fragments")
        if isinstance(embedded, int) and embedded > 0:
            denom = embedded
            denom_source = "result.library_counts.aligned_fragments"

    rows = result["isoforms"]
    full_ids = {row["id"] for row in rows}
    eq_classes: list[tuple[tuple[str, ...], int]] = []
    assigned_total = 0
    for eq in result["support"]["equivalence_classes"]:
        frags = int(eq["fragments"])
        if frags <= 0:
            continue
        compat = tuple(sorted(cid for cid in eq["isoform_ids"] if cid in full_ids))
        if compat:
            eq_classes.append((compat, frags))
            assigned_total += frags

    active_ids = sorted({cid for compat, _ in eq_classes for cid in compat})
    theta: dict[str, float] = {row["id"]: 0.0 for row in rows}
    em_iterations = 0
    em_converged = True
    if active_ids and assigned_total > 0:
        init = 1.0 / len(active_ids)
        for cid in active_ids:
            theta[cid] = init
        em_converged = False
        for iteration in range(1, max_iterations + 1):
            em_iterations = iteration
            expected: dict[str, float] = {cid: 0.0 for cid in active_ids}
            for compat, frags in eq_classes:
                weight_sum = sum(theta[cid] for cid in compat)
                if weight_sum <= 0.0:
                    share = frags / len(compat)
                    for cid in compat:
                        expected[cid] += share
                else:
                    for cid in compat:
                        expected[cid] += frags * (theta[cid] / weight_sum)
            total_exp = sum(expected.values()) or 1.0
            new_theta = {cid: expected[cid] / total_exp for cid in active_ids}
            max_delta = max(abs(new_theta[cid] - theta[cid]) for cid in active_ids)
            theta.update(new_theta)
            if max_delta < float(tolerance):
                em_converged = True
                break

    if denom is not None:
        normalization_scope = "declared_library_fragments"
        tpm_denom = float(denom)
    else:
        normalization_scope = "reconstructed_panel_only"
        tpm_denom = float(assigned_total) if assigned_total > 0 else 0.0

    estimates: dict[str, dict[str, Any]] = {}
    for row in rows:
        cid = row["id"]
        panel_frac = theta[cid]
        est_frags = panel_frac * assigned_total
        transcript_tpm = (1_000_000.0 * est_frags / tpm_denom) if tpm_denom > 0.0 else 0.0
        estimates[cid] = {
            "Length": len(row["sequence"]),
            "estimated_fragments": est_frags,
            "panel_fraction": panel_frac,
            "transcript_tpm": transcript_tpm,
            "TPM": transcript_tpm,
            "NumReads": est_frags,
            "unique_fragments": row.get("unique_fragments", 0),
            "compatible_fragments": row.get("compatible_fragments", 0),
        }

    groups = _indistinguishable(result)
    genes = []
    for gene in sorted({g for row in rows for g in row["gene_ids"]}):
        members = [row for row in rows if gene in row["gene_ids"]]
        ids = {row["id"] for row in members}
        total_tpm = sum(estimates[cid]["transcript_tpm"] for cid in ids)
        ranked: list[dict[str, Any]] = sorted(
            (
                dict(
                    isoform_ids=[cid for cid in group if cid in ids],
                    transcript_tpm=sum(estimates[cid]["transcript_tpm"] for cid in group if cid in ids),
                    tpm=sum(estimates[cid]["transcript_tpm"] for cid in group if cid in ids),
                    estimated_fragments=sum(
                        estimates[cid]["estimated_fragments"] for cid in group if cid in ids
                    ),
                    also_compatible_with_other_genes=any(cid not in ids for cid in group),
                )
                for group in groups
                if ids.intersection(group)
            ),
            key=lambda g: (-g["transcript_tpm"], g["isoform_ids"]),
        )
        for group in ranked:
            group["fraction"] = group["transcript_tpm"] / total_tpm if total_tpm else None
        top = ranked[0] if ranked and total_tpm else None
        supported = top is not None and any(
            row["unique_fragments"] for row in members if row["id"] in top["isoform_ids"]
        )
        unresolved_paths = any(
            gene in row["gene_ids"] and not row["compatible_models"]
            for row in result["partial_sequences"]
        )
        unavailable = any(
            row["gene_id"] == gene
            for row in result.get("target_selection", {}).get("unavailable_transcripts", [])
        )
        searches = [
            row
            for row in result["discovery"].get("genes", [result["discovery"]])
            if row.get("gene_id", gene) == gene
        ]
        stopped = any("repeated_genomic_position" in row.get("limitations", ()) for row in searches)
        dominant = (
            top["isoform_ids"][0]
            if top is not None
            and supported
            and len(top["isoform_ids"]) == 1
            and not top["also_compatible_with_other_genes"]
            and all(row["gene_ids"] == [gene] for row in members if row["id"] in top["isoform_ids"])
            and (len(ranked) == 1 or top["transcript_tpm"] > ranked[1]["transcript_tpm"])
            and not result["discovery"]["truncated"]
            and not stopped
            and not unresolved_paths
            and not unavailable
            else None
        )
        genes.append(
            dict(
                gene_id=gene,
                gene_tpm=total_tpm,
                tpm=total_tpm,
                groups=ranked,
                dominant_isoform_id=dominant,
                dominance="estimated" if dominant else "unresolved" if total_tpm else "not_observed",
                isoform_fractions={
                    cid: estimates[cid]["transcript_tpm"] / total_tpm if total_tpm else None
                    for cid in sorted(ids)
                },
            )
        )

    proteins: dict[str, dict[str, Any]] = defaultdict(
        lambda: dict(
            isoform_ids=[],
            peptide_tpm=0.0,
            tpm=0.0,
            estimated_fragments=0.0,
            observed_coding_tpm=0.0,
            uncovered_reference_coding_tpm=0.0,
        )
    )
    ambiguous_coding = []
    for row in rows:
        products = {c["amino_acids"] for c in row["coding"] if c["status"] == "complete_CDS"}
        if len(products) != 1 or any(c["status"] != "complete_CDS" for c in row["coding"]):
            ambiguous_coding.append(row["id"])
            continue
        group = proteins[next(iter(products))]
        group["isoform_ids"].append(row["id"])
        t_tpm = estimates[row["id"]]["transcript_tpm"]
        group["peptide_tpm"] += t_tpm
        group["tpm"] += t_tpm
        group["estimated_fragments"] += estimates[row["id"]]["estimated_fragments"]
        observed = all(_coding_all_bases_observed(row, c) for c in row["coding"])
        group["observed_coding_tpm" if observed else "uncovered_reference_coding_tpm"] += t_tpm

    result["quantification"] = dict(
        method="long_read_em",
        provenance=provenance or {},
        normalization_scope=normalization_scope,
        denominator_fragments=denom,
        denominator_source=denom_source,
        assigned_full_transcript_fragments=assigned_total,
        fragments_without_full_transcript_assignment=result["support"].get(
            "fragments_without_full_transcript_assignment", 0
        ),
        unassigned_target_fragments=result["support"].get("unassigned_target_fragments", 0),
        em_converged=em_converged,
        em_iterations=em_iterations,
        estimates=estimates,
        indistinguishable_groups=groups,
        genes=genes,
        proteins=[dict(amino_acids=protein, **row) for protein, row in sorted(proteins.items())],
        unresolved_coding_isoforms=ambiguous_coding,
        interpretation=(
            "Model-based long-read RNA abundance (EM over equivalence classes); "
            "neither protein_synthesis_rate nor protein_abundance"
        ),
    )
    return result
