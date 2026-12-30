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

"""Unit tests for strain-adaptive worker budgeting and test.sh strain caps (#1090)."""

from concurrent.futures import Future, ThreadPoolExecutor
import logging
import os
from pathlib import Path
import stat
import subprocess
import sys
import threading

import pytest

from isovar.worker_budget import (
    DEFAULT_ACTIVE_TASK_BYTES,
    GIB,
    OwnLoadTracker,
    SystemStrainSnapshot,
    active_pool_worker_budget,
    adaptive_worker_budget,
    compute_worker_budget,
    linux_worker_budget,
    probe_linux_strain,
    probe_macos_strain,
    probe_system_strain,
    run_adaptive_pool_tasks,
    worker_budget_decision,
)


def test_compute_worker_budget_validates_requested():
    snap = SystemStrainSnapshot(platform="darwin", cpu_count=10, load_1m=1.0, available_memory_bytes=32 * GIB)
    for bad in (0, -2, True, False, "4", 1.5):
        with pytest.raises(ValueError, match="positive integer"):
            compute_worker_budget(bad, snap)  # type: ignore[arg-type]

    # Single-worker request never triggers reduction reasons even under critical strain.
    strained = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=4,
        load_1m=20.0,
        available_memory_bytes=512 * 1024 ** 2,
        memory_pressure="critical",
        swap_used_bytes=15 * GIB,
        swap_total_bytes=16 * GIB,
    )
    decision = compute_worker_budget(1, strained)
    assert decision.allowed == 1
    assert decision.reasons == ()


def test_compute_worker_budget_handles_memory_pressure_swap_and_cpu_load():
    # Calm 10-core machine with 32 GiB free RAM: full requested concurrency.
    calm = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=10,
        load_1m=2.5,
        available_memory_bytes=33 * GIB,
        memory_pressure="normal",
        swap_used_bytes=512 * 1024 ** 2,
        swap_total_bytes=16 * GIB,
    )
    d_calm = compute_worker_budget(6, calm)
    assert d_calm.allowed == 6
    assert d_calm.reasons == ()

    # Memory-only cap: (13 - 1) // 4 == 3.
    low_ram = SystemStrainSnapshot(
        platform="linux",
        cpu_count=16,
        load_1m=1.0,
        available_memory_bytes=13 * GIB,
    )
    d_ram = compute_worker_budget(8, low_ram)
    assert d_ram.allowed == 3
    assert d_ram.reasons == ("memory",)
    assert "available_ram=13.0 GiB" in d_ram.describe_reduction()

    # Memory pressure WARN halves the allowed pool; CRITICAL forces 1.
    warn_snap = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=10,
        load_1m=1.0,
        available_memory_bytes=33 * GIB,
        memory_pressure="warn",
    )
    d_warn = compute_worker_budget(6, warn_snap)
    assert d_warn.allowed == 3
    assert d_warn.reasons == ("memory_pressure=warn",)
    assert "memory_pressure=warn" in d_warn.describe_reduction()

    crit_snap = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=10,
        load_1m=1.0,
        available_memory_bytes=33 * GIB,
        memory_pressure="critical",
    )
    d_crit = compute_worker_budget(6, crit_snap)
    assert d_crit.allowed == 1
    assert d_crit.reasons == ("memory_pressure=critical",)

    # Swap pressure on Linux (fixed swap partition ratio):
    # small swap (< 2 GiB even at high ratio) does not throttle;
    # moderate swap halves; heavy swap forces 1.
    tiny_swap = SystemStrainSnapshot(
        platform="linux",
        cpu_count=10,
        load_1m=1.0,
        available_memory_bytes=33 * GIB,
        swap_used_bytes=1 * GIB,
        swap_total_bytes=1 * GIB,
    )
    assert compute_worker_budget(6, tiny_swap).allowed == 6

    elevated_swap_linux = SystemStrainSnapshot(
        platform="linux",
        cpu_count=10,
        load_1m=1.0,
        available_memory_bytes=33 * GIB,
        swap_used_bytes=3 * GIB,
        swap_total_bytes=4 * GIB,
    )
    d_elev = compute_worker_budget(6, elevated_swap_linux)
    assert d_elev.allowed == 3
    assert d_elev.reasons == ("swap_elevated",)
    assert "swap=3.0/4.0 GiB" in d_elev.describe_reduction()

    critical_swap_linux = SystemStrainSnapshot(
        platform="linux",
        cpu_count=10,
        load_1m=1.0,
        available_memory_bytes=33 * GIB,
        swap_used_bytes=15 * GIB,
        swap_total_bytes=16 * GIB,
    )
    d_swap_crit = compute_worker_budget(6, critical_swap_linux)
    assert d_swap_crit.allowed == 1
    assert d_swap_crit.reasons == ("swap_critical",)

    # Swap pressure on macOS (#1096): macOS grows swap dynamically in 1 GiB steps
    # so cold swap like 4.05/5.00 GiB (81% of dynamic file) with normal pressure
    # and abundant RAM must NOT falsely halve workers.
    calm_macos_cold_swap = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=10,
        load_1m=1.37,
        available_memory_bytes=17 * GIB,
        memory_pressure="normal",
        swap_used_bytes=int(4.05 * GIB),
        swap_total_bytes=5 * GIB,
    )
    d_mac_calm = compute_worker_budget(4, calm_macos_cold_swap)
    assert d_mac_calm.allowed == 4
    assert d_mac_calm.reasons == ()

    # macOS with heavy absolute swap (>= 8 GiB elevated, >= 12 GiB critical)
    # or non-normal pressure + swap (>= 2 GiB elevated, >= 4 GiB critical) DOES throttle.
    mac_elevated_swap = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=10,
        load_1m=1.0,
        available_memory_bytes=33 * GIB,
        memory_pressure="normal",
        swap_used_bytes=9 * GIB,
        swap_total_bytes=10 * GIB,
    )
    d_mac_elev = compute_worker_budget(6, mac_elevated_swap)
    assert d_mac_elev.allowed == 3
    assert d_mac_elev.reasons == ("swap_elevated",)

    mac_warn_swap = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=10,
        load_1m=1.0,
        available_memory_bytes=33 * GIB,
        memory_pressure="warn",
        swap_used_bytes=4 * GIB,
        swap_total_bytes=5 * GIB,
    )
    d_mac_warn = compute_worker_budget(6, mac_warn_swap)
    assert d_mac_warn.allowed == 1
    assert "swap_critical" in d_mac_warn.reasons

    mac_critical_swap = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=10,
        load_1m=1.0,
        available_memory_bytes=33 * GIB,
        memory_pressure="normal",
        swap_used_bytes=13 * GIB,
        swap_total_bytes=14 * GIB,
    )
    d_mac_crit = compute_worker_budget(6, mac_critical_swap)
    assert d_mac_crit.allowed == 1
    assert d_mac_crit.reasons == ("swap_critical",)

    # CPU load headroom: calm <= 50% cores untouched; >50% smoothly bounded; >= cores -> 1.
    half_load = SystemStrainSnapshot(
        platform="linux",
        cpu_count=10,
        load_1m=5.0,
        available_memory_bytes=40 * GIB,
    )
    assert compute_worker_budget(8, half_load).allowed == 8

    busy_load = SystemStrainSnapshot(
        platform="linux",
        cpu_count=10,
        load_1m=7.5,
        available_memory_bytes=40 * GIB,
    )
    d_busy = compute_worker_budget(8, busy_load)
    assert d_busy.allowed == 3
    assert d_busy.reasons == ("cpu_load",)
    assert "load_1m=7.50/10 CPUs" in d_busy.describe_reduction()

    saturated = SystemStrainSnapshot(
        platform="darwin",
        cpu_count=10,
        load_1m=18.25,
        available_memory_bytes=40 * GIB,
    )
    d_sat = compute_worker_budget(8, saturated)
    assert d_sat.allowed == 1
    assert d_sat.reasons == ("cpu_load",)


def test_probe_linux_strain_parses_meminfo_cgroup_psi_swap_and_loadavg(tmp_path):
    proc = tmp_path / "proc"
    group = tmp_path / "cgroup"
    (proc / "self").mkdir(parents=True)
    (proc / "pressure").mkdir(parents=True)
    (group / "job").mkdir(parents=True)

    (proc / "meminfo").write_text(
        f"MemAvailable: {33 * GIB // 1024} kB\n"
        f"SwapTotal: {8 * GIB // 1024} kB\n"
        f"SwapFree: {5 * GIB // 1024} kB\n"
    )
    (proc / "self/cgroup").write_text("0::/job\n")
    (group / "memory.max").write_text("max\n")
    (group / "job/memory.max").write_text(str(25 * GIB))
    (group / "job/memory.stat").write_text(f"anon {4 * GIB}\nfile {2 * GIB}\n")
    (group / "job/cpu.max").write_text("400000 100000\n")
    (proc / "loadavg").write_text("2.80 2.50 2.10 3/400 12345\n")
    (proc / "pressure/memory").write_text(
        "some avg10=12.50 avg60=8.00 avg300=4.00 total=1000\n"
        "full avg10=1.20 avg60=0.50 avg300=0.20 total=100\n"
    )

    snap = probe_linux_strain(proc=proc, cgroup=group)
    assert snap.platform == "linux"
    assert snap.available_memory_bytes == 21 * GIB
    assert snap.swap_total_bytes == 8 * GIB
    assert snap.swap_used_bytes == 3 * GIB
    assert snap.cpu_count == 4
    assert snap.load_1m == pytest.approx(2.8)
    assert snap.memory_pressure == "warn"

    # Memory allows (21-1)//4 = 5 -> warn halves to 2 -> CPU load (4 - 2.8 + 0.5 = 1.7) caps to 1.
    decision = compute_worker_budget(8, snap)
    assert decision.allowed == 1
    assert "memory" in decision.reasons
    assert "memory_pressure=warn" in decision.reasons
    assert "cpu_load" in decision.reasons
    assert linux_worker_budget(8, proc=proc, cgroup=group) == 1

    # Critical PSI forces 1 even with abundant RAM and low load.
    (proc / "loadavg").write_text("0.50 0.50 0.50 1/200 123\n")
    (proc / "pressure/memory").write_text(
        "some avg10=45.00 avg60=20.00 avg300=10.00 total=5000\n"
        "full avg10=12.00 avg60=5.00 avg300=2.00 total=1000\n"
    )
    snap_crit = probe_linux_strain(proc=proc, cgroup=group)
    assert snap_crit.memory_pressure == "critical"
    assert linux_worker_budget(8, proc=proc, cgroup=group) == 1

    # Path traversal in /proc/self/cgroup is safely ignored.
    (proc / "self/cgroup").write_text("0::/../../escape\n")
    snap_safe = probe_linux_strain(proc=proc, cgroup=group)
    assert snap_safe.available_memory_bytes == 33 * GIB


def test_probe_system_strain_live_smoke():
    snap = probe_system_strain()
    assert snap.platform == sys.platform
    if sys.platform == "darwin":
        mac_snap = probe_macos_strain()
        assert mac_snap.cpu_count is not None and mac_snap.cpu_count >= 1
        assert mac_snap.available_memory_bytes is not None and mac_snap.available_memory_bytes > 0
        assert mac_snap.memory_pressure in ("normal", "warn", "critical")
    decision = worker_budget_decision(4)
    assert 1 <= decision.allowed <= 4
    assert 1 <= adaptive_worker_budget(4) <= 4


def test_run_adaptive_pool_tasks_throttles_mid_run_and_recovers(caplog):
    """Mid-run strain drops active in-flight concurrency down to 1 and recovers when eased."""
    clock = [0.0]
    active = 0
    lock = threading.Lock()
    active_at_task: dict[int, int] = {}
    barrier = threading.Barrier(2, timeout=2.0)

    def work(idx: int) -> int:
        nonlocal active
        with lock:
            active += 1
            active_at_task[idx] = active
        if idx in (0, 1):
            # Hold the first two tasks briefly so both overlap under initial budget=2.
            try:
                barrier.wait()
            except threading.BrokenBarrierError:
                pass
        with lock:
            active -= 1
        clock[0] += 3.0
        return idx * 10

    budgets = iter([1, 1, 2, 2])

    def budget_fn(ceiling: int) -> int:
        return next(budgets, 2)

    with caplog.at_level(logging.INFO, logger="isovar"), ThreadPoolExecutor(max_workers=2) as pool:
        results = run_adaptive_pool_tasks(
            pool,
            work,
            range(6),
            max_workers=2,
            budget_fn=budget_fn,
            recheck_interval_seconds=2.0,
            monotonic_fn=lambda: clock[0],
        )

    assert sorted(results) == [0, 10, 20, 30, 40, 50]
    assert max(active_at_task[0], active_at_task[1]) == 2
    assert "Adjusted active worker concurrency from 2 to 1" in caplog.text
    assert "Adjusted active worker concurrency from 1 to 2" in caplog.text


def test_run_adaptive_pool_tasks_cancels_remaining_futures_on_error():
    class FakeExecutor:
        def __init__(self):
            self.submitted: list[Future] = []

        def submit(self, fn, item):
            fut: Future = Future()
            if item == 0:
                fut.set_exception(RuntimeError("boom"))
            self.submitted.append(fut)
            return fut

    fake = FakeExecutor()
    with pytest.raises(RuntimeError, match="boom"):
        run_adaptive_pool_tasks(
            fake,  # type: ignore[arg-type]
            lambda x: x,
            [0, 1, 2],
            max_workers=2,
        )
    assert len(fake.submitted) == 2
    assert fake.submitted[1].cancelled()


def test_run_isovar_reduces_workers_with_strain_warning(monkeypatch, caplog):
    from varcode import load_vcf

    from isovar import main as main_mod
    from isovar.main import run_isovar
    from isovar.worker_budget import SystemStrainSnapshot, WorkerBudgetDecision

    from .testing_helpers import data_path

    bam = data_path("data/b16.f10/b16.combined.sorted.bam")
    variants = list(load_vcf(data_path("data/b16.f10/b16.vcf")))[:2]
    serial = run_isovar(variants, bam, nc_orf_catalog=False, num_workers=1)
    strained = SystemStrainSnapshot(
        platform=sys.platform,
        cpu_count=8,
        load_1m=14.0,
        available_memory_bytes=2 * GIB,
        memory_pressure="warn",
        swap_used_bytes=12 * GIB,
        swap_total_bytes=14 * GIB,
    )
    monkeypatch.setattr(main_mod, "adaptive_worker_budget", lambda requested: 1)
    monkeypatch.setattr(
        main_mod,
        "worker_budget_decision",
        lambda requested: WorkerBudgetDecision(
            requested=requested,
            allowed=1,
            reasons=("memory", "memory_pressure=warn", "swap_critical", "cpu_load"),
            snapshot=strained,
        ),
    )

    with caplog.at_level(logging.WARNING, logger="isovar"):
        res = run_isovar(variants, bam, nc_orf_catalog=False, num_workers=4)

    assert res == serial
    assert "Reducing RNA workers from 2 to 1 due to system strain" in caplog.text
    assert "memory_pressure=warn" in caplog.text


@pytest.mark.skipif(sys.platform != "darwin", reason="macOS mock tool probe test")
def test_test_sh_scales_workers_down_under_macos_strain_and_up_when_calm(tmp_path):
    """test.sh uses min(memory_pressure, vm_stat), VM pressure, swap, and loadavg."""
    repo_root = Path(__file__).resolve().parent.parent
    test_sh = repo_root / "test.sh"

    def run_with_fake_probes(*, cpus: int, mp_pct: int, free_pages: int, pressure: int, load_1m: str, swap: str) -> str:
        fake_bin = tmp_path / f"bin_{pressure}_{load_1m}_{free_pages}"
        fake_bin.mkdir(parents=True, exist_ok=True)

        def write_tool(name: str, body: str) -> None:
            p = fake_bin / name
            p.write_text("#!/usr/bin/env bash\n" + body)
            p.chmod(p.stat().st_mode | stat.S_IXUSR)

        write_tool("getconf", f'case "$1" in _NPROCESSORS_ONLN) echo {cpus};; PAGESIZE) echo 16384;; esac\n')
        write_tool(
            "memory_pressure",
            f'echo "The system has 34359738368 (2097152 pages with a page size of 16384)."\n'
            f'echo "System-wide memory free percentage: {mp_pct}%"\n',
        )
        write_tool(
            "vm_stat",
            f'echo "Pages free: {free_pages}."\n'
            f'echo "Pages speculative: 0."\n'
            f'echo "Pages purgeable: 0."\n'
            f'echo "Pages inactive: 0."\n',
        )
        write_tool(
            "sysctl",
            f'case "$2" in\n'
            f'  hw.logicalcpu) echo {cpus};;\n'
            f'  hw.pagesize) echo 16384;;\n'
            f'  vm.loadavg) echo "{{ {load_1m} 1.00 1.00 }}";;\n'
            f'  kern.memorystatus_vm_pressure_level) echo {pressure};;\n'
            f'  vm.swapusage) echo "{swap}";;\n'
            f'esac\n',
        )
        env = {
            "PATH": f"{fake_bin}:{os.environ.get('PATH', '')}",
            "PYTHON": sys.executable,
            "TEST_SH_ALLOW_CONCURRENT": "1",
        }
        proc = subprocess.run(
            ["bash", str(test_sh), "--version"],
            cwd=repo_root,
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        return proc.stderr

    # 1. Calm 10-core Mac (24 GiB free in both probes, normal pressure, low load/swap) -> 8 workers.
    calm_log = run_with_fake_probes(
        cpus=10,
        mp_pct=75,
        free_pages=1572864,  # 24 GiB
        pressure=1,
        load_1m="1.50",
        swap="total = 2048.00M  used = 128.00M  free = 1920.00M  (encrypted)",
    )
    assert "workers=8 " in calm_log

    # 2. Optimistic memory_pressure (50% = 16 GiB) masked by low vm_stat (2 GiB), WARN pressure,
    #    heavy swap, and high loadavg -> must drop to 1 worker!
    strained_log = run_with_fake_probes(
        cpus=10,
        mp_pct=50,
        free_pages=131072,  # 2 GiB
        pressure=2,
        load_1m="16.50",
        swap="total = 16384.00M  used = 15000.00M  free = 1384.00M  (encrypted)",
    )
    assert "ram_free=2.0GB" in strained_log
    assert "pressure=warn" in strained_log
    assert "swap=14.65/16.00GB(critical)" in strained_log
    assert "workers=1 " in strained_log

    # 3. Moderate load (7.5 on 10 cores) with abundant RAM -> drops from 8 to 3 workers.
    busy_log = run_with_fake_probes(
        cpus=10,
        mp_pct=75,
        free_pages=1572864,
        pressure=1,
        load_1m="7.50",
        swap="total = 2048.00M  used = 100.00M  free = 1948.00M  (encrypted)",
    )
    assert "load_cap=3" in busy_log
    assert "workers=3 " in busy_log

    # 4. #1096: Calm Mac with 15.5 GiB free RAM, normal pressure, low load, and
    #    4.05/5.00 GiB dynamic cold swap (81% ratio) must stay at mem_cap=4, not halve to 2.
    cold_swap_log = run_with_fake_probes(
        cpus=10,
        mp_pct=48,
        free_pages=1015808,  # ~15.5 GiB
        pressure=1,
        load_1m="1.37",
        swap="total = 5120.00M  used = 4147.20M  free = 972.80M  (encrypted)",
    )
    assert "swap=4.05/5.00GB(ok)" in cold_swap_log
    assert "workers=4 " in cold_swap_log


def test_own_load_tracker_ewma_ramp_and_decay():
    """OwnLoadTracker follows the exact kernel 1-minute EWMA (tau=60s) (#1102)."""
    import math

    tracker = OwnLoadTracker(time_constant_seconds=60.0)
    assert tracker.update(24, now=0.0) == pytest.approx(0.0)
    # After 60s of 24 active workers, EWMA reaches 24 * (1 - 1/e).
    load_60 = tracker.current_load(now=60.0)
    assert load_60 == pytest.approx(24.0 * (1.0 - math.exp(-1.0)))
    # After stopping all workers at t=60s and waiting another 60s, EWMA decays by 1/e.
    assert tracker.update(0, now=60.0) == pytest.approx(load_60)
    assert tracker.current_load(now=120.0) == pytest.approx(load_60 * math.exp(-1.0))
    tracker.reset()
    assert tracker.current_load(now=130.0) == 0.0


def test_compute_worker_budget_subtracts_own_load_without_self_throttling():
    """Own 24 workers on a 26-vCPU host must not self-throttle; external load still caps (#1102)."""
    # 24 own workers driving load_1m == 24.0 on 26 vCPUs with 180 GiB free RAM:
    # previously load_cap = floor(26 - 24 + 0.5) = 2! With own_load_1m=24.0,
    # external load is 0.0 so all 24 workers stay active.
    self_only = SystemStrainSnapshot(
        platform="linux",
        cpu_count=26,
        load_1m=24.0,
        available_memory_bytes=180 * GIB,
    )
    assert compute_worker_budget(24, self_only).allowed == 2  # external load == 24.0
    d_self = compute_worker_budget(24, self_only, own_load_1m=24.0)
    assert d_self.allowed == 24
    assert d_self.reasons == ()

    # Genuine external load of 16 cores alongside 24 own workers (total load_1m = 40.0):
    # external_load = 16.0 > 13.0 -> load_cap = floor(26 - 16 + 0.5) = 10.
    with_external = SystemStrainSnapshot(
        platform="linux",
        cpu_count=26,
        load_1m=40.0,
        available_memory_bytes=180 * GIB,
    )
    d_ext = compute_worker_budget(24, with_external, own_load_1m=24.0)
    assert d_ext.allowed == 10
    assert d_ext.reasons == ("cpu_load",)

    with pytest.raises(ValueError, match="own_load_1m"):
        compute_worker_budget(4, self_only, own_load_1m=-1.0)


def test_active_pool_worker_budget_avoids_spawn_ram_double_counting(monkeypatch):
    """Mid-run pool budget uses active-task RAM (1 GiB) rather than 4 GiB spawn cost (#1102)."""
    from isovar import worker_budget as wb

    # 24 workers already spawned and resident, leaving 28 GiB still free:
    # spawn budget (4 GiB/worker) would falsely cap to 6; active budget (1 GiB/task) keeps 24.
    mid_run_snap = SystemStrainSnapshot(
        platform="linux",
        cpu_count=26,
        load_1m=22.0,
        available_memory_bytes=28 * GIB,
    )
    monkeypatch.setattr(wb, "probe_system_strain", lambda: mid_run_snap)
    assert DEFAULT_ACTIVE_TASK_BYTES == 1 * GIB
    assert active_pool_worker_budget(24, own_load_1m=22.0) == 24

    # When free RAM genuinely tightens to 5 GiB, active budget throttles to (5 - 1) // 1 = 4.
    tight_snap = SystemStrainSnapshot(
        platform="linux",
        cpu_count=26,
        load_1m=22.0,
        available_memory_bytes=5 * GIB,
    )
    monkeypatch.setattr(wb, "probe_system_strain", lambda: tight_snap)
    assert active_pool_worker_budget(24, own_load_1m=22.0) == 4


def test_run_adaptive_pool_tasks_updates_and_resets_load_tracker():
    """run_adaptive_pool_tasks updates load_tracker during execution and zeroes it on exit (#1102)."""
    clock = [0.0]
    tracker = OwnLoadTracker(time_constant_seconds=60.0)
    seen_loads: list[float] = []

    def work(idx: int) -> int:
        clock[0] += 5.0
        seen_loads.append(tracker.current_load(now=clock[0]))
        return idx * 2

    with ThreadPoolExecutor(max_workers=2) as pool:
        out = run_adaptive_pool_tasks(
            pool,
            work,
            range(4),
            max_workers=2,
            budget_fn=lambda n: n,
            monotonic_fn=lambda: clock[0],
            load_tracker=tracker,
        )
    assert sorted(out) == [0, 2, 4, 6]
    assert any(load > 0.0 for load in seen_loads)
    # After exit, active_workers is reset to 0 so tracked load decays cleanly.
    load_after = tracker.current_load(now=clock[0])
    assert tracker.current_load(now=clock[0] + 60.0) < load_after
