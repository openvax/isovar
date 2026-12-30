"""Share expensive test inputs within a single pytest worker."""

import pytest


@pytest.fixture(scope="session")
def sid_read_path():
    from tests import sid_data

    return sid_data.cached_paths()


@pytest.fixture(scope="session")
def osteosarc_bams(tmp_path_factory, sid_read_path):
    """Sort and index each immutable fixture once per worker, sharing paths only."""
    import json
    from pathlib import Path

    import pysam

    manifest = Path(__file__).parent / "data" / "osteosarc" / "manifest.json"
    directory = tmp_path_factory.mktemp("osteosarc")
    result = {}
    for name, data in json.loads(manifest.read_text())["datasets"].items():
        sam = sid_read_path("osteosarc/" + data["file"])
        bam = directory / (name + ".bam")
        pysam.sort("--no-PG", "-o", str(bam), str(sam))
        pysam.index(str(bam))
        result[name] = bam
    return result


def pytest_configure(config):
    """Refresh installed indexes once before collection and xdist worker startup."""
    import os

    if hasattr(config, "workerinput") or config.option.collectonly or "PYTEST_CURRENT_TEST" in os.environ:
        return

    from pyensembl import EnsemblRelease

    releases = (("human", 75), ("human", 87), ("human", 95), ("human", 115), ("mouse", 102))
    for species, release in releases:
        with EnsemblRelease(release, species=species) as genome:
            # Missing or read-only installations may be intentional. Never download here.
            state = genome.inspect_data()
            if not state["installed"]:
                continue
            database = state["files"]["gtf_index"].path
            if os.access(database, os.W_OK) and os.access(os.path.dirname(database), os.W_OK):
                genome.upgrade_index()
