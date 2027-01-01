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

"""System-strain-adaptive worker budgeting for macOS and Linux multiprocessing pools."""

from __future__ import annotations

from collections.abc import Callable, Iterable
from concurrent.futures import FIRST_COMPLETED, Executor, Future, wait
import ctypes
import ctypes.util
from dataclasses import dataclass
import math
import os
from pathlib import Path
import sys
import threading
import time
from typing import Any, Literal, TypeVar

from .logging import get_logger

logger = get_logger(__name__)

GIB = 1024 ** 3
DEFAULT_BYTES_PER_WORKER = 4 * GIB
DEFAULT_ACTIVE_TASK_BYTES = 1 * GIB
DEFAULT_RESERVE_BYTES = 1 * GIB
DEFAULT_RECHECK_INTERVAL_SECONDS = 2.0
LOAD_AVG_1M_TIME_CONSTANT_SECONDS = 60.0

MemoryPressureLevel = Literal["normal", "warn", "critical"]

T = TypeVar("T")
R = TypeVar("R")

# Mach host_statistics64 constants from <mach/host_info.h> and <mach/vm_statistics.h>.
_HOST_VM_INFO64 = 4
_HOST_VM_INFO64_COUNT = 38


class _MacXswUsage(ctypes.Structure):
    _fields_ = [
        ("xsu_total", ctypes.c_uint64),
        ("xsu_avail", ctypes.c_uint64),
        ("xsu_used", ctypes.c_uint64),
        ("xsu_pagesize", ctypes.c_uint32),
        ("xsu_encrypted", ctypes.c_bool),
    ]


class _MacVMStatistics64(ctypes.Structure):
    _fields_ = [
        ("free_count", ctypes.c_uint32),
        ("active_count", ctypes.c_uint32),
        ("inactive_count", ctypes.c_uint32),
        ("wire_count", ctypes.c_uint32),
        ("zero_fill_count", ctypes.c_uint64),
        ("reactivations", ctypes.c_uint64),
        ("pageins", ctypes.c_uint64),
        ("pageouts", ctypes.c_uint64),
        ("faults", ctypes.c_uint64),
        ("cow_faults", ctypes.c_uint64),
        ("lookups", ctypes.c_uint64),
        ("hits", ctypes.c_uint64),
        ("purges", ctypes.c_uint64),
        ("purgeable_count", ctypes.c_uint32),
        ("speculative_count", ctypes.c_uint32),
        ("decompressions", ctypes.c_uint64),
        ("compressions", ctypes.c_uint64),
        ("swapins", ctypes.c_uint64),
        ("swapouts", ctypes.c_uint64),
        ("compressor_page_count", ctypes.c_uint32),
        ("throttled_count", ctypes.c_uint32),
        ("external_page_count", ctypes.c_uint32),
        ("internal_page_count", ctypes.c_uint32),
        ("total_uncompressed_pages_in_compressor", ctypes.c_uint64),
    ]


@dataclass(frozen=True, slots=True)
class SystemStrainSnapshot:
    """Point-in-time memory, pressure, swap, and CPU load observations.

    Parameters
    ----------
    platform : str
        Normalized platform identifier (for example ``"darwin"`` or ``"linux"``).
    cpu_count : int or None
        Effective available logical CPUs (bounded by cgroup quota on Linux).
    load_1m : float or None
        1-minute system load average.
    available_memory_bytes : int or None
        Conservative estimate of immediately usable memory in bytes.
    memory_pressure : {"normal", "warn", "critical"}
        Kernel memory-pressure tier from macOS VM pressure level or Linux PSI.
    swap_used_bytes : int or None
        Currently allocated swap space in bytes.
    swap_total_bytes : int or None
        Total configured swap space in bytes.
    """

    platform: str
    cpu_count: int | None = None
    load_1m: float | None = None
    available_memory_bytes: int | None = None
    memory_pressure: MemoryPressureLevel = "normal"
    swap_used_bytes: int | None = None
    swap_total_bytes: int | None = None


@dataclass(frozen=True, slots=True)
class WorkerBudgetDecision:
    """Result of bounding a requested worker count against live system strain."""

    requested: int
    allowed: int
    reasons: tuple[str, ...]
    snapshot: SystemStrainSnapshot

    def describe_reduction(self) -> str:
        """Format a concise diagnostic summary for logs."""
        parts: list[str] = []
        snap = self.snapshot
        if snap.available_memory_bytes is not None:
            parts.append(f"available_ram={snap.available_memory_bytes / GIB:.1f} GiB")
        if snap.memory_pressure != "normal":
            parts.append(f"memory_pressure={snap.memory_pressure}")
        if (
            snap.swap_used_bytes is not None
            and snap.swap_total_bytes is not None
            and snap.swap_total_bytes > 0
        ):
            parts.append(
                f"swap={snap.swap_used_bytes / GIB:.1f}/{snap.swap_total_bytes / GIB:.1f} GiB"
            )
        if snap.load_1m is not None and snap.cpu_count is not None:
            parts.append(f"load_1m={snap.load_1m:.2f}/{snap.cpu_count} CPUs")
        if self.reasons:
            parts.append("reasons=" + ",".join(self.reasons))
        return ", ".join(parts) if parts else "system strain"


def _parse_linux_psi_avg10(text: str) -> tuple[float | None, float | None]:
    """Extract ``(some_avg10, full_avg10)`` from ``/proc/pressure/memory``."""
    some_avg10: float | None = None
    full_avg10: float | None = None
    for line in text.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        kind = tokens[0]
        if kind not in ("some", "full"):
            continue
        for token in tokens[1:]:
            if token.startswith("avg10="):
                try:
                    value = float(token.split("=", 1)[1])
                except ValueError:
                    continue
                if kind == "some":
                    some_avg10 = value
                else:
                    full_avg10 = value
                break
    return some_avg10, full_avg10


def _cgroup_paths(proc: Path, cgroup: Path) -> list[Path]:
    """Return enclosing cgroup v2 directories for the current process."""
    groups = [cgroup]
    try:
        for line in (proc / "self/cgroup").read_text().splitlines():
            if line.startswith("0::/") and ".." not in Path(line[3:]).parts:
                for part in Path(line[4:]).parts:
                    groups.append(groups[-1] / part)
    except OSError:
        pass
    return groups


def probe_linux_strain(
    *,
    proc: Path = Path("/proc"),
    cgroup: Path = Path("/sys/fs/cgroup"),
) -> SystemStrainSnapshot:
    """Collect Linux memory, cgroup, PSI, swap, and CPU load observations.

    When synthetic ``proc`` or ``cgroup`` roots are passed (for unit testing),
    only files inside those roots are consulted so live host load or CPUs
    never leak into deterministic tests.
    """
    is_live_host = proc == Path("/proc")
    available_candidates: list[int] = []
    swap_total: int | None = None
    swap_free: int | None = None
    try:
        for line in (proc / "meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                available_candidates.append(int(line.split()[1]) * 1024)
            elif line.startswith("SwapTotal:"):
                swap_total = int(line.split()[1]) * 1024
            elif line.startswith("SwapFree:"):
                swap_free = int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass

    groups = _cgroup_paths(proc, cgroup)
    cpu_quota_cap: int | None = None
    for group in groups:
        try:
            limit = int((group / "memory.max").read_text())
        except (OSError, ValueError):
            pass
        else:
            try:
                for line in (group / "memory.stat").read_text().splitlines():
                    if line.startswith("anon "):
                        limit -= int(line.split()[1])
                        break
            except (OSError, ValueError, IndexError):
                pass
            available_candidates.append(limit)

        try:
            cpu_tokens = (group / "cpu.max").read_text().split()
            if len(cpu_tokens) >= 2 and cpu_tokens[0] != "max":
                quota = int(cpu_tokens[0])
                period = int(cpu_tokens[1])
                if quota > 0 and period > 0:
                    cap = max(1, quota // period)
                    cpu_quota_cap = cap if cpu_quota_cap is None else min(cpu_quota_cap, cap)
        except (OSError, ValueError, IndexError):
            pass

    pressure: MemoryPressureLevel = "normal"
    try:
        some_avg10, full_avg10 = _parse_linux_psi_avg10((proc / "pressure/memory").read_text())
        if (full_avg10 is not None and full_avg10 >= 10.0) or (
            some_avg10 is not None and some_avg10 >= 40.0
        ):
            pressure = "critical"
        elif some_avg10 is not None and some_avg10 >= 10.0:
            pressure = "warn"
    except OSError:
        pass

    load_1m: float | None = None
    try:
        load_tokens = (proc / "loadavg").read_text().split()
        if load_tokens:
            load_1m = float(load_tokens[0])
    except (OSError, ValueError, IndexError):
        if is_live_host:
            try:
                load_1m = float(os.getloadavg()[0])
            except OSError:
                load_1m = None

    cpu_count: int | None = os.cpu_count() if is_live_host else None
    if cpu_quota_cap is not None:
        cpu_count = cpu_quota_cap if cpu_count is None else min(cpu_count, cpu_quota_cap)

    swap_used: int | None = None
    if swap_total is not None and swap_free is not None:
        swap_used = max(0, swap_total - swap_free)

    return SystemStrainSnapshot(
        platform="linux",
        cpu_count=cpu_count,
        load_1m=load_1m,
        available_memory_bytes=min(available_candidates) if available_candidates else None,
        memory_pressure=pressure,
        swap_used_bytes=swap_used,
        swap_total_bytes=swap_total,
    )


def _macos_libc() -> Any | None:
    lib_path = ctypes.util.find_library("c")
    if not lib_path:
        return None
    try:
        return ctypes.CDLL(lib_path)
    except OSError:
        return None


def probe_macos_strain() -> SystemStrainSnapshot:
    """Collect macOS memory, VM pressure level, swap, and CPU load without subprocesses."""
    cpu_count = os.cpu_count()
    load_1m: float | None = None
    try:
        load_1m = float(os.getloadavg()[0])
    except OSError:
        load_1m = None

    available_memory_bytes: int | None = None
    pressure: MemoryPressureLevel = "normal"
    swap_used: int | None = None
    swap_total: int | None = None

    libc = _macos_libc()
    if libc is not None:
        # 1. Mach host_statistics64 for conservative free + reclaimable page budget.
        try:
            if ctypes.sizeof(_MacVMStatistics64) == _HOST_VM_INFO64_COUNT * 4:
                vmstat = _MacVMStatistics64()
                count = ctypes.c_uint32(_HOST_VM_INFO64_COUNT)
                mach_host_self = libc.mach_host_self
                mach_host_self.restype = ctypes.c_uint32
                rc = libc.host_statistics64(
                    mach_host_self(),
                    _HOST_VM_INFO64,
                    ctypes.byref(vmstat),
                    ctypes.byref(count),
                )
                if rc == 0:
                    page_size = os.sysconf("SC_PAGE_SIZE")
                    usable_pages = (
                        vmstat.free_count
                        + vmstat.speculative_count
                        + vmstat.purgeable_count
                        + int(0.5 * vmstat.inactive_count)
                    )
                    available_memory_bytes = int(usable_pages) * int(page_size)
        except (AttributeError, OSError, ValueError):
            pass

        # 2. Kernel memory pressure level (1=normal, 2=warn, 4=critical).
        try:
            level = ctypes.c_int(0)
            size = ctypes.c_size_t(ctypes.sizeof(level))
            rc = libc.sysctlbyname(
                b"kern.memorystatus_vm_pressure_level",
                ctypes.byref(level),
                ctypes.byref(size),
                None,
                0,
            )
            if rc == 0:
                if level.value >= 4:
                    pressure = "critical"
                elif level.value >= 2:
                    pressure = "warn"
        except (AttributeError, OSError):
            pass

        # 3. Swap utilization from vm.swapusage.
        try:
            xsw = _MacXswUsage()
            size = ctypes.c_size_t(ctypes.sizeof(xsw))
            rc = libc.sysctlbyname(
                b"vm.swapusage",
                ctypes.byref(xsw),
                ctypes.byref(size),
                None,
                0,
            )
            if rc == 0 and xsw.xsu_total > 0:
                swap_used = int(xsw.xsu_used)
                swap_total = int(xsw.xsu_total)
        except (AttributeError, OSError):
            pass

    return SystemStrainSnapshot(
        platform="darwin",
        cpu_count=cpu_count,
        load_1m=load_1m,
        available_memory_bytes=available_memory_bytes,
        memory_pressure=pressure,
        swap_used_bytes=swap_used,
        swap_total_bytes=swap_total,
    )


def probe_system_strain() -> SystemStrainSnapshot:
    """Inspect current host memory, pressure, swap, and CPU load on Linux or macOS."""
    if sys.platform == "linux":
        return probe_linux_strain()
    if sys.platform == "darwin":
        return probe_macos_strain()
    load_1m: float | None = None
    try:
        load_1m = float(os.getloadavg()[0])
    except (AttributeError, OSError):
        load_1m = None
    return SystemStrainSnapshot(
        platform=sys.platform,
        cpu_count=os.cpu_count(),
        load_1m=load_1m,
    )


class OwnLoadTracker:
    """Kernel-matched 1-minute EWMA of active workers owned by this process (#1102).

    Linux and macOS ``load_1m`` include this process's own worker pool and decay
    with time constant ``tau = 60s`` (``alpha = 1 - exp(-dt / 60)``). Subtracting
    this tracker's estimate from OS ``load_1m`` isolates external CPU load so an
    already-running pool never self-throttles down to 1-2 workers mid-run or
    across sequential phases.
    """

    def __init__(self, *, time_constant_seconds: float = LOAD_AVG_1M_TIME_CONSTANT_SECONDS) -> None:
        if time_constant_seconds <= 0:
            raise ValueError(
                f"time_constant_seconds must be positive, got {time_constant_seconds!r}"
            )
        self._tau = float(time_constant_seconds)
        self._lock = threading.Lock()
        self._load_1m = 0.0
        self._active_workers = 0
        self._last_time: float | None = None

    def _advance_unlocked(self, now: float) -> None:
        if self._last_time is None:
            self._last_time = now
            return
        dt = now - self._last_time
        if dt > 0.0:
            decay = math.exp(-dt / self._tau)
            self._load_1m = self._load_1m * decay + self._active_workers * (1.0 - decay)
            self._last_time = now

    def update(self, active_workers: int, *, now: float | None = None) -> float:
        """Advance EWMA to ``now`` and record a new active-worker count."""
        ts = time.monotonic() if now is None else float(now)
        clamped = max(0, int(active_workers))
        with self._lock:
            self._advance_unlocked(ts)
            self._active_workers = clamped
            return self._load_1m

    def current_load(self, *, now: float | None = None) -> float:
        """Return the decayed 1-minute EWMA at ``now`` without changing active count."""
        ts = time.monotonic() if now is None else float(now)
        with self._lock:
            self._advance_unlocked(ts)
            return self._load_1m

    def reset(self) -> None:
        """Reset tracked load and active count to zero."""
        with self._lock:
            self._load_1m = 0.0
            self._active_workers = 0
            self._last_time = None


PROCESS_OWN_LOAD_TRACKER = OwnLoadTracker()


def resolve_decompression_threads(requested_threads: int | str, *, available_cpus: int | None = None) -> int:
    """Validate a single handle's thread count, resolving auto to at most four CPUs."""
    if isinstance(requested_threads, str) and requested_threads.strip().lower() == "auto":
        return min(4, available_cpus or probe_system_strain().cpu_count or os.cpu_count() or 1)
    if isinstance(requested_threads, bool) or not isinstance(requested_threads, int) or requested_threads < 1:
        raise ValueError(
            f"decompression_threads must be a positive integer or 'auto', got {requested_threads!r}"
        )
    return requested_threads


def resolve_worker_decompression_threads(
    requested_threads: int | str,
    pool_workers: int,
    *,
    available_cpus: int | None = None,
) -> int:
    """Share the available decompression budget across a fixed worker pool.

    Parameters
    ----------
    requested_threads : int or {"auto"}
        Requested threads per handle. Auto requests up to four.
    pool_workers : int
        Maximum concurrent processes using the pool.
    available_cpus : int, optional
        CPU budget. Defaults to the system probe including Linux cgroup limits.

    Returns
    -------
    int
        Threads per worker handle, with a minimum of one even on a saturated host.
    """
    if isinstance(pool_workers, bool) or not isinstance(pool_workers, int) or pool_workers < 1:
        raise ValueError(f"pool_workers must be a positive integer, got {pool_workers!r}")
    if available_cpus is not None and (
        isinstance(available_cpus, bool) or not isinstance(available_cpus, int) or available_cpus < 1
    ):
        raise ValueError(f"available_cpus must be a positive integer, got {available_cpus!r}")
    if type(requested_threads) is int and requested_threads == 1:
        return 1
    cpus = available_cpus or probe_system_strain().cpu_count or os.cpu_count() or 1
    requested = resolve_decompression_threads(requested_threads, available_cpus=cpus)
    return max(1, min(requested, cpus // pool_workers))


def compute_worker_budget(
    requested: int,
    snapshot: SystemStrainSnapshot,
    *,
    per_worker_bytes: int = DEFAULT_BYTES_PER_WORKER,
    reserve_bytes: int = DEFAULT_RESERVE_BYTES,
    own_load_1m: float = 0.0,
) -> WorkerBudgetDecision:
    """Bound ``requested`` workers against ``snapshot`` memory, pressure, swap, and CPU load.

    Parameters
    ----------
    requested : int
        Caller-requested maximum worker count (must be ``>= 1``).
    snapshot : SystemStrainSnapshot
        Host memory, pressure, swap, and load observations.
    per_worker_bytes : int, optional
        Estimated memory per worker/active task (default 4 GiB for pool spawn).
    reserve_bytes : int, optional
        Memory reserved for the parent process and OS headroom (default 1 GiB).
    own_load_1m : float, optional
        Estimated 1-minute load average contributed by this process's own
        active workers, subtracted from ``snapshot.load_1m`` so a running pool
        never double-counts its own CPU usage as external strain (#1102).

    Returns
    -------
    WorkerBudgetDecision
        Allowed worker count (in ``[1, requested]``) and the strain factors
        that capped it.
    """
    if isinstance(requested, bool) or not isinstance(requested, int) or requested < 1:
        raise ValueError(f"requested workers must be a positive integer, got {requested!r}")
    if isinstance(own_load_1m, bool) or not isinstance(own_load_1m, (int, float)) or own_load_1m < 0:
        raise ValueError(f"own_load_1m must be a non-negative number, got {own_load_1m!r}")
    if requested == 1:
        return WorkerBudgetDecision(requested=1, allowed=1, reasons=(), snapshot=snapshot)

    allowed = requested
    reasons: list[str] = []

    if snapshot.available_memory_bytes is not None:
        mem_cap = max(1, (snapshot.available_memory_bytes - reserve_bytes) // per_worker_bytes)
        if mem_cap < allowed:
            allowed = mem_cap
            reasons.append("memory")

    if snapshot.memory_pressure == "critical":
        if allowed > 1:
            allowed = 1
            reasons.append("memory_pressure=critical")
    elif snapshot.memory_pressure == "warn":
        warn_cap = max(1, allowed // 2)
        if warn_cap < allowed:
            allowed = warn_cap
            reasons.append("memory_pressure=warn")

    if (
        snapshot.swap_used_bytes is not None
        and snapshot.swap_total_bytes is not None
        and snapshot.swap_total_bytes > 0
    ):
        swap_used = max(0, snapshot.swap_used_bytes)
        if snapshot.platform == "darwin":
            # macOS grows dynamic swap files in 1 GiB steps (~ceil(used)+1 GiB)
            # and keeps cold pages in swap even with abundant free RAM and normal
            # pressure, so ratio-based thresholds false-trigger (#1096).
            if swap_used >= 12 * GIB or (
                snapshot.memory_pressure != "normal" and swap_used >= 4 * GIB
            ):
                if allowed > 1:
                    allowed = 1
                    reasons.append("swap_critical")
            elif swap_used >= 8 * GIB or (
                snapshot.memory_pressure != "normal" and swap_used >= 2 * GIB
            ):
                swap_cap = max(1, allowed // 2)
                if swap_cap < allowed:
                    allowed = swap_cap
                    reasons.append("swap_elevated")
        else:
            swap_ratio = swap_used / snapshot.swap_total_bytes
            if (swap_used >= 4 * GIB and swap_ratio >= 0.75) or (
                swap_used >= 8 * GIB and swap_ratio >= 0.50
            ):
                if allowed > 1:
                    allowed = 1
                    reasons.append("swap_critical")
            elif swap_used >= 2 * GIB and swap_ratio >= 0.50:
                swap_cap = max(1, allowed // 2)
                if swap_cap < allowed:
                    allowed = swap_cap
                    reasons.append("swap_elevated")

    if (
        snapshot.cpu_count is not None
        and snapshot.cpu_count >= 1
        and snapshot.load_1m is not None
    ):
        cpus = snapshot.cpu_count
        external_load_1m = max(0.0, float(snapshot.load_1m) - float(own_load_1m))
        if external_load_1m > 0.5 * cpus:
            load_cap = max(1, math.floor(cpus - external_load_1m + 0.5))
            if load_cap < allowed:
                allowed = load_cap
                reasons.append("cpu_load")

    return WorkerBudgetDecision(
        requested=requested,
        allowed=allowed,
        reasons=tuple(reasons),
        snapshot=snapshot,
    )


def worker_budget_decision(
    requested: int,
    *,
    snapshot: SystemStrainSnapshot | None = None,
    per_worker_bytes: int = DEFAULT_BYTES_PER_WORKER,
    reserve_bytes: int = DEFAULT_RESERVE_BYTES,
    own_load_1m: float | None = None,
) -> WorkerBudgetDecision:
    """Compute a :class:`WorkerBudgetDecision` using ``snapshot`` or a live system probe."""
    resolved_snapshot = probe_system_strain() if snapshot is None else snapshot
    if own_load_1m is None:
        resolved_own_load = (
            PROCESS_OWN_LOAD_TRACKER.current_load() if snapshot is None else 0.0
        )
    else:
        resolved_own_load = float(own_load_1m)
    return compute_worker_budget(
        requested,
        resolved_snapshot,
        per_worker_bytes=per_worker_bytes,
        reserve_bytes=reserve_bytes,
        own_load_1m=resolved_own_load,
    )


def adaptive_worker_budget(requested: int) -> int:
    """Return a strain-bounded worker count for spawning a pool on macOS or Linux.

    Parameters
    ----------
    requested : int
        Caller-requested maximum worker count (``>= 1``).

    Returns
    -------
    int
        Safe worker count in ``[1, requested]`` accounting for available RAM,
        OS memory pressure, swap saturation, and external 1-minute CPU load.
    """
    return worker_budget_decision(requested).allowed


def active_pool_worker_budget(
    requested: int,
    *,
    own_load_1m: float | None = None,
    per_active_task_bytes: int = DEFAULT_ACTIVE_TASK_BYTES,
    reserve_bytes: int = DEFAULT_RESERVE_BYTES,
) -> int:
    """Return a mid-run active-task cap for an already-spawned worker pool (#1102).

    Because pool worker processes are already resident in memory and contribute
    to OS ``load_1m``, mid-run concurrency checks subtract this process's own
    tracked 1-minute load EWMA and budget ``per_active_task_bytes`` (1 GiB)
    of incremental working RAM rather than re-charging the 4 GiB spawn cost.
    """
    return worker_budget_decision(
        requested,
        per_worker_bytes=per_active_task_bytes,
        reserve_bytes=reserve_bytes,
        own_load_1m=own_load_1m,
    ).allowed


def linux_worker_budget(
    requested: int,
    *,
    proc: Path = Path("/proc"),
    cgroup: Path = Path("/sys/fs/cgroup"),
) -> int:
    """Bound spawned workers using Linux ``/proc`` and cgroup v2 strain signals.

    Retained for backwards compatibility with callers inspecting Linux ``proc``
    and ``cgroup`` trees directly; new code should prefer
    :func:`adaptive_worker_budget`.
    """
    snapshot = probe_linux_strain(proc=proc, cgroup=cgroup)
    return compute_worker_budget(requested, snapshot).allowed


def run_adaptive_pool_tasks(
    executor: Executor,
    fn: Callable[[T], R],
    tasks: Iterable[T],
    *,
    max_workers: int,
    budget_fn: Callable[[int], int] | None = None,
    recheck_interval_seconds: float = DEFAULT_RECHECK_INTERVAL_SECONDS,
    monotonic_fn: Callable[[], float] = time.monotonic,
    load_tracker: OwnLoadTracker | None = None,
) -> list[R]:
    """Execute ``tasks`` on ``executor`` while adapting active concurrency to live strain.

    Submits at most ``active_limit`` tasks concurrently (initialized to
    ``min(max_workers, len(tasks))``) and periodically re-evaluates
    ``budget_fn(max_workers)`` as tasks finish so newly queued batches throttle
    down under mid-run memory or CPU spikes and recover once pressure eases.

    Parameters
    ----------
    executor : concurrent.futures.Executor
        Worker pool executor.
    fn : callable
        Picklable task callable accepting one item from ``tasks``.
    tasks : iterable
        Work items to submit.
    max_workers : int
        Upper bound on simultaneously active futures.
    budget_fn : callable, optional
        Function taking ``max_workers`` and returning the current safe
        concurrency cap in ``[1, max_workers]``. When ``adaptive_worker_budget``
        is supplied, mid-run checks automatically use
        :func:`active_pool_worker_budget` with live own-load tracking so a busy
        pool never self-throttles (#1102). When ``None``, stays fixed at
        ``max_workers``.
    recheck_interval_seconds : float, optional
        Minimum wall-clock seconds between mid-run strain re-checks (default 2.0).
    monotonic_fn : callable, optional
        Monotonic clock source (injectable for unit tests).
    load_tracker : OwnLoadTracker, optional
        Explicit own-load EWMA tracker (defaults to ``PROCESS_OWN_LOAD_TRACKER``
        when using live budgeting).

    Returns
    -------
    list
        Completed task results in completion order.
    """
    task_list = list(tasks)
    if not task_list:
        return []
    ceiling = max(1, int(max_workers))
    active_limit = min(ceiling, len(task_list))
    task_iter = iter(task_list)
    exhausted = False
    in_flight: set[Future[R]] = set()
    results: list[R] = []
    last_check = monotonic_fn()

    uses_live_budget = (
        budget_fn is adaptive_worker_budget
        or budget_fn is active_pool_worker_budget
    )
    effective_budget_fn = (
        active_pool_worker_budget
        if budget_fn is adaptive_worker_budget
        else budget_fn
    )
    tracker = load_tracker if load_tracker is not None else (
        PROCESS_OWN_LOAD_TRACKER if uses_live_budget else None
    )
    tracker_clock = monotonic_fn if load_tracker is not None else time.monotonic

    try:
        while True:
            submitted = False
            while not exhausted and len(in_flight) < active_limit:
                try:
                    item = next(task_iter)
                except StopIteration:
                    exhausted = True
                    break
                in_flight.add(executor.submit(fn, item))
                submitted = True

            if submitted and tracker is not None:
                tracker.update(len(in_flight), now=tracker_clock())

            if not in_flight:
                break

            done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED)
            if tracker is not None:
                tracker.update(len(in_flight), now=tracker_clock())
            for fut in done:
                results.append(fut.result())

            if not exhausted and effective_budget_fn is not None:
                now = monotonic_fn()
                if now - last_check >= recheck_interval_seconds:
                    last_check = now
                    new_limit = max(1, min(ceiling, int(effective_budget_fn(ceiling))))
                    if new_limit != active_limit:
                        logger.info(
                            "Adjusted active worker concurrency from %d to %d (ceiling=%d) "
                            "in response to live system strain.",
                            active_limit,
                            new_limit,
                            ceiling,
                        )
                        active_limit = new_limit
    except BaseException:
        for fut in in_flight:
            fut.cancel()
        raise
    finally:
        if tracker is not None:
            tracker.update(0, now=tracker_clock())

    return results
