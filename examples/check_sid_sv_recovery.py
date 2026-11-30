"""Verify the complete selected recovery scope against original BAM records.

Native samtools recounts every input and its requested regional records.
Biotite translates every ORF; the best-supported candidate per pair also
gets an independent SAM sequence/fragment recount. This does not establish
translation, tumor specificity, RNA polarity or independent cell abundance.
"""

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import subprocess
import tempfile

import pysam

from examples.check_sid_sv_pilot import check_candidate
from examples.recover_sid_sv_pilot import coverage
from examples.sid_sv_audit import acquisition, reconstruct, references
from examples.sid_sv_audit.biotite_verify import translate_dna
from examples.sid_sv_audit.inventory import digest, identity, load_inventory, read_json, write_json
from examples.sid_sv_audit.json_projection import candidate_evidence


def view_producer(directory, result, default_run, producers, pins):
    """Validate an explicitly pinned successor to a preserved unresolved view."""
    request = result['request']
    key = '/'.join(request[field] for field in ('source_id', 'geometry_id', 'orientation'))
    if key not in producers:
        return default_run

    def pinned(entry):
        path = (directory / entry['path']).resolve()
        if not path.is_relative_to(directory.resolve()) or digest(path) != entry['sha256']:
            raise ValueError('Changed or outside recovery producer control')
        pins[str(path.relative_to(directory.resolve()))] = entry['sha256']
        return read_json(path)

    producer = producers[key]
    previous, run = pinned(producer['previous_outcome']), pinned(producer['run'])
    if ('reconstruction' in previous or 'candidates' in previous or 'support_acquisition' in previous
            or previous['status'] not in {'reconstruction_timeout', 'reconstruction_interrupted', 'not_assessable'}):
        raise ValueError('Recovery successor must preserve a previously unresolved outcome')
    scientific = ('inventory_sha256', 'references_sha256', 'acquisition_sha256', 'parameters',
                  'source_id', 'geometry_id', 'orientation')
    if any(previous['request'][field] != request[field] for field in scientific):
        raise ValueError('Recovery successor changed scientific inputs or discovery settings')
    if any(request[field] != run[field] for field in ('engine_id', 'isovar_version', 'parameters', 'max_seconds')):
        raise ValueError('Recovery successor does not match its declared producer')
    if producer['result_sha256'] != digest(reconstruct.result_path(
            directory, request['source_id'], request['geometry_id'], request['orientation'])):
        raise ValueError('Recovery successor outcome changed')
    return run


def verify(directory, output, *, allow_unresolved=False):
    """Verify completed views and, when requested, account for recorded failures."""
    directory, output = Path(directory), Path(output)
    manifest, reference = load_inventory(directory), references.load(directory)
    selection = read_json(directory / "recovery-selection.json")
    run = read_json(directory / "recovery-run.json")
    batches = {b["geometries"][0]: b for b in read_json(directory / "batches.json")}
    observed = coverage(directory, selection, batches)
    if not observed["all_inputs_acquired"] or (
            not allow_unresolved and not observed["all_views_reconstructed"]):
        raise ValueError("Recovery verification requires every selected input and reconstruction")
    if any("result_sha256" not in row for row in observed["outcomes"]):
        raise ValueError("Recovery verification requires a recorded outcome for every selected view")
    pins = {name: digest(directory / name) for name in (
        "inventory.json.gz", "references.json.gz", "recovery-selection.json", "recovery-run.json", "batches.json")}
    producer_path = directory / 'reconstruction-producers.json'
    producers = {}
    if producer_path.exists():
        declared = read_json(producer_path)
        producers = declared['views']
        expected = {'/'.join(row[field] for field in ('source_id', 'geometry_id', 'orientation'))
                    for row in observed['outcomes']}
        if declared['schema_version'] != 1 or not set(producers) <= expected:
            raise ValueError('Invalid reconstruction producer declarations')
        pins[producer_path.name] = digest(producer_path)
    rows, checks, outcomes = [], [], Counter()
    translations = completed_views = 0
    for pair in selection["pairs"]:
        sid, gid = pair["source_id"], pair["geometry_id"]
        batch = batches[gid]
        leaves, receipts = acquisition.acquisition_tree(directory, sid, batch["id"])
        assert len(leaves) == 1
        receipt = next(iter(leaves.values()))
        assert receipt["status"] in acquisition.USABLE_STATUSES
        assert receipt["request"]["source_identity"] == identity(manifest["sources"][sid])
        for key in ("bam", "index"):
            assert digest(receipt[key]["path"]) == receipt[key]["sha256"]
        for bid in receipts:
            path = directory / "sources" / sid / (bid + ".json")
            pins[str(path.relative_to(directory))] = digest(path)
        bam_path = receipt["bam"]["path"]
        native_total = int(subprocess.run(["samtools", "view", "-c", bam_path],
                                         capture_output=True, check=True).stdout)
        assert native_total == receipt["receipt"]["records"]
        with tempfile.TemporaryDirectory() as temporary:
            bed = Path(temporary) / "regions.bed"
            bed.write_text("".join("%s\t%d\t%d\n" % tuple(region) for region in batch["regions"]))
            native_regional = int(subprocess.run(["samtools", "view", "-c", "-M", "-L", str(bed), bam_path],
                                                capture_output=True, check=True).stdout)
        candidates, views = [], {}
        for orientation in ("forward", "reverse"):
            path = reconstruct.result_path(directory, sid, gid, orientation)
            result = read_json(path)
            request = result["request"]
            producer = view_producer(directory, result, run, producers, pins)
            assert request["engine_id"] == producer["engine_id"]
            assert request["parameters"]["dense_support"]
            assert request["acquisition_sha256"] == identity(receipt)
            assert request["inventory_sha256"] == pins["inventory.json.gz"]
            assert request["references_sha256"] == pins["references.json.gz"]
            assert (request["source_id"], request["geometry_id"], request["orientation"]) == (sid, gid, orientation)
            pins[str(path.relative_to(directory))] = digest(path)
            outcomes[result["status"]] += 1
            if "reconstruction" not in result:
                if (result["status"] not in {"reconstruction_timeout", "reconstruction_interrupted", "not_assessable"}
                        or "candidates" in result or "support_acquisition" in result):
                    raise ValueError("Unresolved outcome must retain unknown reconstruction/support counts")
                views[orientation] = dict(status=result["status"], candidates=None,
                                          records=None, support_acquisition=None,
                                          reason=result.get("reason", result.get("error")),
                                          input_limitations=result["input_limitations"], reconstructed=False)
                continue
            completed_views += 1
            support = result["support_acquisition"]
            assert support["records_complete"] and support["records_scanned"] == native_total
            detail_path = directory / result["reconstruction"]["path"]
            assert digest(detail_path) == result["reconstruction"]["sha256"]
            pins.update({str(p.relative_to(directory)): digest(p) for p in (path, detail_path)})
            views[orientation] = {key: result[key] for key in (
                "status", "records", "discovery", "support_acquisition", "input_limitations")}
            views[orientation]["candidates"] = len(result["candidates"])
            views[orientation]["reconstructed"] = True
            for candidate in result["candidates"]:
                nt = candidate["nucleotide_sequence"]
                aa = translate_dna(nt, table=1)
                assert aa.rstrip("*") == candidate["amino_acids"]
                assert aa.endswith("*") == candidate["ends_with_stop_codon"]
                translations += 1
                candidates.append(dict(candidate, source_id=sid, geometry_id=gid, orientation=orientation))
        if candidates:
            candidate = max(candidates, key=lambda c: c["rna_support"]["fragments"])
            result = read_json(reconstruct.result_path(directory, sid, gid, candidate["orientation"]))
            details = candidate_evidence(directory / result["reconstruction"]["path"], candidate)
            check = check_candidate(candidate, details, reference)
            expected = set(check["original_record_hashes"].values())
            names = {details["original_records"][key].split("\t", 1)[0]
                     for key in check["original_record_hashes"]}
            found = set()
            with pysam.AlignmentFile(bam_path) as bam:
                for read in bam:
                    if read.query_name in names:
                        found.add(sha256(read.to_string().encode()).hexdigest())
            assert expected <= found
            check["original_bam_records_verified"] = len(expected)
            checks.append(check)
        rows.append(dict(pair=pair["pair"], source_id=sid, geometry_id=gid,
                         nominations=manifest["geometries"][gid]["nominations"],
                         acquisition_status=receipt["status"], regional_alignment_records=native_regional,
                         acquired_records=native_total, bam_sha256=receipt["bam"]["sha256"], views=views))
    ledger = dict(scope=selection["scope"], intended_pairs=observed["expected_pairs"],
                  intended_views=observed["expected_views"], accounted_views=sum(outcomes.values()),
                  verified_reconstructed_views=completed_views,
                  unresolved_views=observed["expected_views"] - completed_views,
                  all_views_reconstructed=observed["all_views_reconstructed"],
                  outcome_counts=dict(outcomes), rows=rows, independent_checks=checks,
                  independent_orf_translations=translations, pins=pins,
                  code_sha256=digest(__file__), full_catalogue_complete=False)
    assert ledger["accounted_views"] == ledger["intended_views"]
    write_json(output / "recovery-checks.json.gz", ledger)
    return ledger


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--allow-unresolved", action="store_true",
                        help="Retain recorded failures with unknown support; still verify every acquired input")
    args = parser.parse_args()
    ledger = verify(args.directory, args.output, allow_unresolved=args.allow_unresolved)
    print(ledger["outcome_counts"], "independently translated ORFs:", ledger["independent_orf_translations"])


if __name__ == "__main__":
    main()
