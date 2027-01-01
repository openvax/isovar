# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for CPU-bounded worker decompression thread forwarding (#1151)."""

from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace

import pytest
from varcode import StructuralVariant

from isovar import (
    resolve_worker_decompression_threads,
    run_isovar,
)
from isovar.cli.main_args import run_isovar_from_parsed_args
from isovar.nomination_runner import (
    init_nomination_worker,
    run_sv_variants,
)
from tests.test_sv_integration import (
    PicklableTestGenome,
    _write_chimeric_bam,
)
from tests.testing_helpers import data_path


def test_resolve_worker_decompression_threads_clamps_to_cpu_headroom():
    # Wide 48-vCPU host with 24 workers: 48 // 24 = 2 threads/worker (no oversubscription).
    assert resolve_worker_decompression_threads(4, 24, available_cpus=48) == 2
    assert resolve_worker_decompression_threads(2, 24, available_cpus=48) == 2
    # Low-concurrency SV tail on 48-vCPU host: 4 workers each get full requested 4 threads.
    assert resolve_worker_decompression_threads(4, 4, available_cpus=48) == 4
    # Saturated pool (pool_workers == available_cpus) clamps safely to 1.
    assert resolve_worker_decompression_threads(4, 48, available_cpus=48) == 1
    assert resolve_worker_decompression_threads(4, 64, available_cpus=48) == 1
    # Explicit 1 always returns 1 without probing CPUs.
    assert resolve_worker_decompression_threads(1, 4, available_cpus=48) == 1
    # Auto uses at most four threads per worker.
    assert resolve_worker_decompression_threads("auto", 24, available_cpus=48) == 2
    assert resolve_worker_decompression_threads("auto", 4, available_cpus=48) == 4
    assert resolve_worker_decompression_threads("auto", 48, available_cpus=48) == 1

    with pytest.raises(ValueError, match="decompression_threads"):
        resolve_worker_decompression_threads(0, 2, available_cpus=8)
    with pytest.raises(ValueError, match="decompression_threads"):
        resolve_worker_decompression_threads("fast", 2, available_cpus=8)
    with pytest.raises(ValueError, match="pool_workers"):
        resolve_worker_decompression_threads(2, 0, available_cpus=8)


def test_run_isovar_and_sv_pool_forward_bounded_worker_decompression_threads(tmp_path, monkeypatch):
    captured_worker_threads = []

    class SpyPoolExecutor(ProcessPoolExecutor):
        def __init__(self, *args, initializer=None, initargs=(), **kwargs):
            if initializer is init_nomination_worker and initargs:
                captured_worker_threads.append((kwargs.get("max_workers"), initargs[1]))
            super().__init__(*args, initializer=initializer, initargs=initargs, **kwargs)

    # Simulate a 6-vCPU host running 2 workers with decompression_threads=4 -> 3 threads/worker.
    monkeypatch.setattr(
        "isovar.worker_budget.probe_system_strain",
        lambda: SimpleNamespace(cpu_count=6),
    )
    monkeypatch.setattr(
        "isovar.main.adaptive_worker_budget",
        lambda requested: requested,
    )
    monkeypatch.setattr(
        "isovar.nomination_runner.adaptive_worker_budget",
        lambda requested: requested,
    )
    monkeypatch.setattr("isovar.main.ProcessPoolExecutor", SpyPoolExecutor)
    monkeypatch.setattr("isovar.nomination_runner.ProcessPoolExecutor", SpyPoolExecutor)

    # 1. Small-variant parallel run_isovar
    vcf = data_path("data/b16.f10/b16.vcf")
    bam = data_path("data/b16.f10/b16.combined.sorted.bam")
    results = run_isovar(
        variants=vcf,
        alignment_file=bam,
        num_workers=2,
        decompression_threads=4,
    )
    assert len(results) == 4
    assert captured_worker_threads == [(2, 3)]

    # 2. SV-only parallel run_sv_variants (with 2 distinct SV nominations)
    genome = PicklableTestGenome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    sv_bam = _write_chimeric_bam(tmp_path)
    sv1 = StructuralVariant("1", 1030, "BND", ref="T", alt="T[2:2001[", mate_contig="2", mate_start=2001, genome=genome)
    sv2 = StructuralVariant("1", 15000, "DEL", end=16000, ref="N", alt="<DEL>", genome=genome)
    captured_worker_threads.clear()
    sv_results = run_sv_variants(
        [sv1, sv2],
        str(sv_bam),
        genome=genome,
        num_workers=2,
        decompression_threads="auto",
    )
    assert len(sv_results) == 2
    assert captured_worker_threads == [(2, 3)]


@pytest.mark.parametrize("threads", [4, "auto"])
def test_cli_run_isovar_from_parsed_args_forwards_decompression_threads(monkeypatch, threads):
    from isovar.cli.isovar_main import make_parser

    seen = {}

    def fake_run_isovar(**kwargs):
        seen.update(kwargs)
        return []

    monkeypatch.setattr("isovar.main.run_isovar", fake_run_isovar)
    vcf = data_path("data/b16.f10/b16.vcf")
    bam = data_path("data/b16.f10/b16.combined.sorted.bam")
    args = make_parser().parse_args([
        "--vcf", vcf,
        "--bam", bam,
        "--num-workers", "2",
        "--num-rna-decompression-threads", str(threads),
    ])
    run_isovar_from_parsed_args(args)
    assert seen["num_workers"] == 2
    assert seen["decompression_threads"] == threads
