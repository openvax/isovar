"""Tests for :mod:`isovar.json_files`, the shared JSON reader/writer."""

import gzip
import json
import pytest

from isovar.json_files import publish_json, read_json, write_json


def test_write_json_sort_keys_and_trailing_newline(tmp_path):
    path = tmp_path / "out.json"
    write_json(path, {"b": 1, "a": 2}, sort_keys=True)
    assert path.read_text() == '{\n  "a": 2,\n  "b": 1\n}\n'
    write_json(path, {"b": 1, "a": 2})
    assert path.read_text().startswith('{\n  "b"')
    assert read_json(path) == {"b": 1, "a": 2}


def test_write_json_canonical_plain_and_gzip_and_streaming_reader(tmp_path):
    plain = tmp_path / "canonical.json"
    compressed = tmp_path / "canonical.json.gz"
    payload = {"b": [1, 2], "a": "value"}
    write_json(plain, payload, canonical=True)
    write_json(compressed, payload, canonical=True)
    assert plain.read_text() == '{"a":"value","b":[1,2]}\n'
    assert gzip.decompress(compressed.read_bytes()) == b'{"a":"value","b":[1,2]}\n'
    assert read_json(plain, loader=json.load) == payload
    assert read_json(compressed, loader=json.load) == payload
    with pytest.raises(ValueError):
        write_json(plain, {"bad": float("nan")}, canonical=True)
    assert read_json(plain) == payload
    assert sorted(p.name for p in tmp_path.iterdir()) == ["canonical.json", "canonical.json.gz"]


def test_publish_json_gzip_auto_detection_and_force_overwrite_1065_1066(tmp_path):
    """#1065, #1066: publish_json auto-compresses .gz paths, keeps no-clobber default, and supports force=True."""
    plain = tmp_path / "result.json"
    gz = tmp_path / "result.json.gz"
    publish_json(plain, {"v": 1})
    publish_json(gz, {"v": 1})
    assert plain.read_text() == '{"v":1}\n'
    assert gz.read_bytes()[:2] == b"\x1f\x8b"
    assert read_json(plain) == {"v": 1}
    assert read_json(gz) == {"v": 1}

    # Default force=False refuses to overwrite existing files and leaves them intact.
    with pytest.raises(FileExistsError):
        publish_json(plain, {"v": 2})
    with pytest.raises(FileExistsError):
        publish_json(gz, {"v": 2})
    assert read_json(plain) == {"v": 1}
    assert read_json(gz) == {"v": 1}

    # force=True atomically replaces both plain and gzipped files.
    publish_json(plain, {"v": 2}, force=True)
    publish_json(gz, {"v": 2}, force=True)
    assert read_json(plain) == {"v": 2}
    assert read_json(gz) == {"v": 2}


def test_cli_force_overwrites_published_json_outputs_1065_1076(tmp_path, monkeypatch):
    """#1065, #1066, #1076: --force overwrites existing JSON/JSON.gz across rna-features, rna-origin, viral-rna, and isoforms."""
    from contextlib import nullcontext
    from isovar.cli import (
        isovar_isoforms,
        isovar_rna_features,
        isovar_rna_origin,
        isovar_viral,
    )

    # 1. rna-features (--force on .json and .json.gz)
    feat_req = tmp_path / "features.json"
    feat_req.write_text('{"paths":[{"sequence":"","positions":[],"features":[]}]}')
    for fname in ("feat.json", "feat.json.gz"):
        out = tmp_path / fname
        out.write_text('{"old":true}')
        monkeypatch.setattr(isovar_rna_features, "rna_path_context", lambda *_a, **_kw: nullcontext((None, None, None)))
        monkeypatch.setattr("isovar.rna_feature_measurement.measure_rna_path_features", lambda *_a, **_kw: [])
        with pytest.raises(SystemExit) as err:
            isovar_rna_features.run([
                "--bam", "unused.bam", "--features", str(feat_req),
                "--sample-id", "S", "--source", "L", "-o", str(out),
            ])
        assert err.value.code == 2
        assert out.read_text() == '{"old":true}'
        isovar_rna_features.run([
            "--bam", "unused.bam", "--features", str(feat_req),
            "--sample-id", "S", "--source", "L", "-o", str(out), "--force",
        ])
        assert read_json(out)["schema"] == "isovar.rna_feature_measurements.v1"

    # 2. rna-origin (--force on .json and .json.gz)
    hyp_req = tmp_path / "hypotheses.json"
    hyp_req.write_text('{"schema":"isovar.rna_origin_panel.v1","hypotheses":[]}')
    for fname in ("origin.json", "origin.json.gz"):
        out = tmp_path / fname
        out.write_text('{"old":true}')
        monkeypatch.setattr(isovar_rna_origin, "rna_path_context", lambda *_a, **_kw: nullcontext((None, None, None)))
        monkeypatch.setattr("isovar.rna_origin.assess_rna_origin", lambda *_a, **_kw: {"schema": "isovar.rna_origin.v1"})
        isovar_rna_origin.run([
            "--bam", "unused.bam", "--hypotheses", str(hyp_req),
            "--sample-id", "S", "--source", "L", "-o", str(out), "--force",
        ])
        assert read_json(out) == {"schema": "isovar.rna_origin.v1"}

    # 3. isoforms quantify-long-reads (--force into existing dir with existing isoforms.json)
    iso_in = tmp_path / "in_isoforms.json"
    iso_in.write_text(json.dumps({
        "schema": "isovar.antigen_isoforms.v1",
        "sample_id": "S1",
        "isoforms": [
            {"id": "iso1", "origin": "annotated", "sequence": "ATGAAACCC", "gene_ids": ["G1"],
             "annotated_transcript_ids": ["T1"], "unique_fragments": 2, "compatible_fragments": 2, "coding": []}
        ],
        "support": {"equivalence_classes": [{"isoform_ids": ["iso1"], "fragments": 2}]},
    }))
    iso_dir = tmp_path / "iso_out"
    iso_dir.mkdir()
    (iso_dir / "isoforms.json").write_text('{"old":true}')
    isovar_isoforms.run([
        "quantify-long-reads", "--input", str(iso_in), "--output-dir", str(iso_dir), "--force",
    ])
    assert read_json(iso_dir / "isoforms.json")["quantification"]["method"] == "long_read_em"

    # 4. viral-rna (--force into existing dir with existing viral.json)
    dummy_bam = tmp_path / "v.bam"
    dummy_bam.write_bytes(b"bam")
    dummy_fa = tmp_path / "v.fa"
    dummy_fa.write_text(">HPV16\nACGT\n")
    viral_dir = tmp_path / "viral_out"
    viral_dir.mkdir()
    (viral_dir / "viral.json").write_text('{"old":true}')

    class _StubBam:
        header = type("H", (), {"to_dict": lambda self: {}})()

    monkeypatch.setattr(isovar_viral, "rna_path_context", lambda *_a, **_kw: nullcontext((_StubBam(), None, None)))
    monkeypatch.setattr(
        "isovar.viral_sequences.reconstruct_viral_sequences",
        lambda *_a, **_kw: {
            "schema": "isovar.viral_sequences.v1",
            "input": {},
            "sequences": [],
            "support": {"target_fragments": 0},
            "discovery": {"truncated": False},
        },
    )
    monkeypatch.setattr("isovar.viral_sequences.write_viral_fasta", lambda *_a, **_kw: None)
    monkeypatch.setattr("isovar.viral_coding.write_viral_proteins", lambda *_a, **_kw: None)
    isovar_viral.run([
        "--bam", str(dummy_bam), "--genome-fasta", str(dummy_fa),
        "--sample-id", "S1", "--alignment-reference", "custom", "--contig", "HPV16",
        "--output-dir", str(viral_dir), "--force",
    ])
    assert read_json(viral_dir / "viral.json")["schema"] == "isovar.viral_sequences.v1"
