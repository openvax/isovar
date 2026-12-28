"""Derive per-locus phasing error bounds from truth-labeled control BAMs."""

from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path

from .help import HelpArgumentParser
from .input_args import add_manifest_arg
from .output_args import add_log_level_arg, add_output_file_arg
from ..logging import configure_cli_logging, get_logger
from .validation import check_outputs, input_error

logger = get_logger(__name__)

_COLLECTOR_OPTIONS = frozenset((
    "use_secondary_alignments", "use_duplicate_reads", "min_mapping_quality",
    "soft_clips", "trim_adapters", "trim_poly_a", "merge_overlapping_fragments",
    "use_reads_without_base_qualities",
))


def _read_groups(bam):
    return {entry["ID"]: entry for entry in bam.header.to_dict().get("RG", ())}


def _check_group(bam, group, metadata):
    header_group = _read_groups(bam).get(group)
    if header_group is None:
        raise ValueError("Read group %s is absent from %s" % (group, bam.filename))
    if header_group.get("PL", "").upper() != metadata["platform"].upper():
        raise ValueError("Read group %s platform differs from BAM header" % group)


def _group_evidence(evidence, group=None):
    from ..read_evidence import ReadEvidence
    from ..read_identity import source_read_ids

    buckets, observed = [], set()
    for allele in ("ref", "alt", "other"):
        selected = []
        for read in getattr(evidence, allele + "_reads"):
            groups = {key[0] for key in source_read_ids(read)}
            if len(groups) != 1:
                raise ValueError("Collected reads need one unambiguous read group")
            observed.update(groups)
            if group is None or group in groups:
                selected.append(read)
        buckets.append(selected)
    if group is None:
        return observed
    return ReadEvidence(evidence.trimmed_base1_start, evidence.trimmed_ref,
                        evidence.trimmed_alt, *buckets)


def _calibrate(manifest, base_path=Path(".")):
    from pysam import AlignmentFile, FastaFile
    from varcode import Variant
    from ..file_identity import file_sha256
    from ..phasing_calibration import PhasingControl, calibrate_phasing_error_rates
    from ..read_collector import ReadCollector
    from ..soft_clip_screening import resolve_soft_clips

    if not isinstance(manifest, dict) or not isinstance(manifest.get("targets"), list):
        raise ValueError("Manifest needs a targets list")
    collector_options = manifest.get("read_collector_options", {})
    if not isinstance(collector_options, dict) or set(collector_options) - _COLLECTOR_OPTIONS:
        raise ValueError("Unsupported read_collector_options")
    for key, value in collector_options.items():
        if key == "min_mapping_quality":
            if type(value) is not int or value < 0:
                raise ValueError("min_mapping_quality must be a nonnegative integer")
        elif key == "soft_clips":
            if not isinstance(value, str):
                raise ValueError("soft_clips must be a string")
            resolve_soft_clips(value)
        elif type(value) is not bool:
            raise ValueError("%s must be boolean" % key)
    collector = ReadCollector(**collector_options)
    target_metadata, controls = {}, []
    with ExitStack() as stack:
        reference_path = str((base_path / manifest["reference_fasta"]).resolve())
        reference_fasta = stack.enter_context(FastaFile(reference_path))
        bams, evidence_cache, hashes = {}, {}, {}
        for target in manifest["targets"]:
            locus = target["variant"]
            variant = Variant(locus["contig"], locus["start"], locus["ref"],
                              locus["alt"], normalize_contig_names=False)
            if variant in target_metadata:
                raise ValueError("Duplicate target variant")
            target_metadata[variant] = target["read_groups"]
            context_start = target["context_start"]
            if type(context_start) is not int or context_start < 1:
                raise ValueError("context_start must be a positive 1-based position")
            for metadata in target["read_groups"].values():
                context = metadata["context"]
                context_end = context_start + len(context) - 1
                variant_end = variant.start + max(len(variant.ref), 1) - 1
                if variant.start < context_start or variant_end > context_end:
                    raise ValueError("Sequence context must span the target variant")
                observed = reference_fasta.fetch(variant.contig, context_start - 1,
                                                 context_end).upper()
                if observed != context.upper():
                    raise ValueError("Declared sequence context differs from reference FASTA")
                reference_allele = reference_fasta.fetch(
                    variant.contig, variant.start - 1, variant.start - 1 + len(variant.ref)).upper()
                if reference_allele != variant.ref.upper():
                    raise ValueError("Target reference allele differs from reference FASTA")
            target_path = str((base_path / target["target_bam"]).resolve())
            if target_path not in bams:
                bams[target_path] = stack.enter_context(AlignmentFile(target_path))
            target_hash = hashes.setdefault(target_path, file_sha256(target_path))
            target_bam = bams[target_path]
            if set(_read_groups(target_bam)) != set(target["read_groups"]):
                raise ValueError("Target BAM read groups differ from the manifest")
            for group, metadata in target["read_groups"].items():
                _check_group(target_bam, group, metadata)
            target_sq = {sq["SN"]: sq for sq in target_bam.header.to_dict()["SQ"]}
            if variant.contig not in target_sq:
                raise ValueError("Target BAM has no sequence for %s" % variant.contig)
            if target_sq[variant.contig]["LN"] != reference_fasta.get_reference_length(variant.contig):
                raise ValueError("Target BAM and reference FASTA contig lengths differ")
            target_evidence = collector.read_evidence_for_variant(variant, target_bam)
            if _group_evidence(target_evidence) - set(target["read_groups"]):
                raise ValueError("Target reads contain an uncalibrated read group")
            for entry in target["controls"]:
                path = str((base_path / entry["bam"]).resolve())
                if path == target_path:
                    raise ValueError("A control BAM must be independent of the target BAM")
                control_hash = hashes.setdefault(path, file_sha256(path))
                if control_hash == target_hash:
                    raise ValueError(
                        "A control BAM must be independent of the target BAM (identical file content)"
                    )
                if path not in bams:
                    bams[path] = stack.enter_context(AlignmentFile(path))
                control_bam = bams[path]
                _check_group(control_bam, entry["read_group"], entry)
                control_sq = {sq["SN"]: sq for sq in control_bam.header.to_dict()["SQ"]}
                if variant.contig not in control_sq:
                    raise ValueError("Control BAM has no sequence for %s" % variant.contig)
                target_contig, control_contig = target_sq[variant.contig], control_sq[variant.contig]
                if target_contig["LN"] != control_contig["LN"] or (
                        target_contig.get("M5") != control_contig.get("M5")):
                    raise ValueError("Control and target BAM reference sequences differ")
                evidence_key = (path, variant)
                if evidence_key not in evidence_cache:
                    evidence_cache[evidence_key] = collector.read_evidence_for_variant(
                        variant, control_bam)
                    if _group_evidence(evidence_cache[evidence_key]) - set(_read_groups(control_bam)):
                        raise ValueError("Control reads contain an undeclared read group")
                evidence = _group_evidence(evidence_cache[evidence_key], entry["read_group"])
                controls.append(PhasingControl(
                    variant=variant, truth=entry["truth"],
                    read_group=entry["read_group"], source=entry["source"],
                    platform=entry["platform"], basecaller=entry["basecaller"],
                    library=entry["library"],
                    biological_context=entry["biological_context"],
                    reference=entry["reference"], context=entry["context"],
                    evidence=evidence))
    return calibrate_phasing_error_rates(
        controls, target_metadata, confidence=manifest.get("confidence", 0.95))


def make_parser(prog="isovar calibrate-phasing"):
    parser = HelpArgumentParser(prog=prog, description=__doc__)
    add_manifest_arg(
        parser,
        required=True,
        type=Path,
        help="JSON target loci and independent true-ref/true-alt control BAMs",
    )
    add_output_file_arg(
        parser,
        required=True,
        type=Path,
        help="JSON profile file accepted by isovar --phasing-error-rates",
    )
    parser.add_argument("--report", required=True, type=Path,
                        help="JSON audit report with per-group counts and confidence bounds")
    add_log_level_arg(parser)
    return parser


def manifest_input_paths(manifest, base_path: Path) -> list[Path]:
    """Collect input files declared inside a phasing-calibration manifest."""
    if not isinstance(manifest, dict):
        return []
    paths: list[Path] = []
    ref_fasta = manifest.get("reference_fasta")
    if isinstance(ref_fasta, str) and ref_fasta:
        paths.append((base_path / ref_fasta).resolve())
    targets = manifest.get("targets")
    if isinstance(targets, list):
        for target in targets:
            if not isinstance(target, dict):
                continue
            target_bam = target.get("target_bam")
            if isinstance(target_bam, str) and target_bam:
                paths.append((base_path / target_bam).resolve())
            controls = target.get("controls")
            if isinstance(controls, list):
                for entry in controls:
                    if not isinstance(entry, dict):
                        continue
                    control_bam = entry.get("bam")
                    if isinstance(control_bam, str) and control_bam:
                        paths.append((base_path / control_bam).resolve())
    return paths


def run(args=None, *, prog=None):
    from .. import __version__

    parser = make_parser(prog or "isovar calibrate-phasing")
    options = parser.parse_args(args)
    configure_cli_logging(options.log_level)
    try:
        output = options.output.expanduser()
        report = options.report.expanduser()
        check_outputs(
            options,
            output,
            report,
            output_attrs=("output", "report"),
            allow_missing_parent=True,
        )
        manifest_path = options.manifest.expanduser()
        manifest_bytes = manifest_path.read_bytes()
        manifest = json.loads(manifest_bytes)
        base_dir = manifest_path.resolve().parent
        check_outputs(
            options,
            output,
            report,
            output_attrs=("output", "report"),
            extra_inputs=manifest_input_paths(manifest, base_dir),
            allow_missing_parent=True,
        )
        calibration = _calibrate(manifest, base_dir)
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w") as handle:
            json.dump(calibration.profile_rows(), handle, indent=2)
            handle.write("\n")
        files = [dict(contig=target["variant"]["contig"], start=target["variant"]["start"],
                      ref=target["variant"]["ref"], alt=target["variant"]["alt"],
                      source=entry["source"], truth=entry["truth"],
                      read_group=entry["read_group"],
                      bam=str((manifest_path.resolve().parent / entry["bam"]).resolve()))
                 for target in manifest["targets"] for entry in target["controls"]]
        report.parent.mkdir(parents=True, exist_ok=True)
        with report.open("w") as handle:
            json.dump({"isovar_version": __version__,
                       "manifest_sha256": sha256(manifest_bytes).hexdigest(),
                       "confidence": calibration.confidence,
                       "read_collector_options": manifest.get("read_collector_options", {}),
                       "reference_fasta": str((manifest_path.resolve().parent /
                                                manifest["reference_fasta"]).resolve()),
                       "target_files": [dict(**target["variant"],
                                             bam=str((manifest_path.resolve().parent /
                                                      target["target_bam"]).resolve()))
                                        for target in manifest["targets"]],
                       "control_files": files, "controls": calibration.report}, handle, indent=2)
            handle.write("\n")
        logger.info("Wrote %s and %s", output, report)
    except KeyError as error:
        input_error(parser, "Missing manifest entry %s" % error)
    except (OSError, TypeError, ValueError) as error:
        input_error(parser, error)


if __name__ == "__main__":
    run()
