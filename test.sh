#!/usr/bin/env bash
# Run the isovar test suite with a memory- and CPU-aware pytest-xdist
# worker count and machine-wide local serialization across OpenVax repos.
#
# Protections:
#   - Cross-repo local lock (flock): serializes concurrent local ./test.sh
#     runs across OpenVax checkouts on the same machine (auto-released by
#     the OS kernel on exit/crash; skipped in CI or nested test runs).
#   - Memory & strain budget: uses conservative min(memory_pressure, vm_stat)
#     on macOS and /proc/meminfo on Linux, reserves RAM_RESERVE_GB for OS/apps,
#     factors in live 1-minute CPU load average, kernel memory pressure
#     (macOS kern.memorystatus_vm_pressure_level / Linux PSI), and swap
#     utilization, and fails safe to 1 worker when probes fail.
#   - No crash-respawn hydra: adds --max-worker-restart=0 under xdist.
#   - Safe -n guard: rejects -n auto / -n logical / -n N > WORKERS.
#   - BLAS/OpenMP thread pinning to 1 per worker.
#
# Tunables (env vars):
#   PER_WORKER_GB            per-worker memory budget in GB (default: 2.5)
#   RAM_RESERVE_GB           RAM reserved for OS/apps in GB (default: 4 locally, 0 in CI)
#   TEST_SH_MIN              floor on workers (default: 1)
#   TEST_SH_MAX              hard ceiling on workers (default: unset)
#   TEST_SH_IGNORE_STRAIN    set to 1 to disable live load/pressure/swap throttling
#   TEST_SH_ALLOW_CONCURRENT set to 1 to skip the machine-wide local test lock
#   OPENVAX_TEST_LOCK_FILE   override lock file path

set -eo pipefail

PER_WORKER_GB="${PER_WORKER_GB:-2.5}"
if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" ]]; then
    RAM_RESERVE_GB="${RAM_RESERVE_GB:-0}"
else
    RAM_RESERVE_GB="${RAM_RESERVE_GB:-4}"
fi
TEST_SH_MIN="${TEST_SH_MIN:-1}"
TEST_SH_MAX="${TEST_SH_MAX:-0}"
TEST_SH_IGNORE_STRAIN="${TEST_SH_IGNORE_STRAIN:-0}"
TEST_SH_ALLOW_CONCURRENT="${TEST_SH_ALLOW_CONCURRENT:-0}"
OPENVAX_TEST_LOCK_FILE="${OPENVAX_TEST_LOCK_FILE:-/tmp/openvax-pytest-${UID:-$(id -u)}.lock}"

log() { printf '[test.sh] %s\n' "$*" >&2; }

# Pin BLAS/OpenMP/Accelerate/loky threads to 1 per xdist worker.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
export NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS:-1}"
export POLARS_MAX_THREADS="${POLARS_MAX_THREADS:-1}"
export RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-1}"
export LOKY_MAX_CPU_COUNT="${LOKY_MAX_CPU_COUNT:-1}"

resolve_python() {
    local candidate
    local resolved_python
    if [[ -n "${PYTHON:-}" ]]; then
        candidate="${PYTHON}"
    elif [[ -n "${VIRTUAL_ENV:-}" && -x "${VIRTUAL_ENV}/bin/python" ]]; then
        candidate="${VIRTUAL_ENV}/bin/python"
    elif [[ -x ".venv/bin/python" ]]; then
        candidate=".venv/bin/python"
    else
        candidate="python3"
    fi

    if ! resolved_python="$(command -v "${candidate}" 2>/dev/null)" || \
        [[ ! -f "${resolved_python}" || ! -x "${resolved_python}" ]]; then
        log "Python interpreter not found or not executable: ${candidate}"
        exit 1
    fi
    if [[ "${resolved_python}" != /* ]]; then
        resolved_python="${PWD}/${resolved_python#./}"
    fi
    PYTHON="${resolved_python}"
    export PYTHON
}

resolve_python

case "$(uname -s)" in
    Darwin) OS=macos ;;
    Linux)  OS=linux ;;
    *)      OS=unknown ;;
esac

cpu_count() {
    local n=""
    if command -v getconf >/dev/null 2>&1; then
        n=$(getconf _NPROCESSORS_ONLN 2>/dev/null || true)
    fi
    if [[ -z "$n" && "$OS" == "macos" ]]; then
        n=$(sysctl -n hw.logicalcpu 2>/dev/null || true)
    fi
    if [[ -z "$n" && -r /proc/cpuinfo ]]; then
        n=$(grep -c '^processor' /proc/cpuinfo 2>/dev/null || true)
    fi
    if [[ -z "$n" || "$n" -lt 1 ]]; then n=1; fi
    echo "$n"
}

cpu_cap() {
    local c="$1"
    if   (( c <= 1 )); then echo 1
    elif (( c <= 3 )); then echo $(( c - 1 ))
    else                    echo $(( c - 2 ))
    fi
}

mac_available_bytes() {
    local mp=""
    local vm=""
    if command -v memory_pressure >/dev/null 2>&1; then
        mp=$(memory_pressure -Q 2>/dev/null | awk '
            /The system has [0-9]+/ { total = $4 }
            /System-wide memory free percentage:/ {
                gsub(/%/, "", $NF); pct = $NF
            }
            END {
                if (total > 0 && pct != "") printf "%.0f\n", total * pct / 100.0
            }
        ' || true)
        if ! [[ "$mp" =~ ^[0-9]+$ ]] || (( mp <= 0 )); then
            mp=""
        fi
    fi
    local page_size=""
    page_size=$(getconf PAGESIZE 2>/dev/null || true)
    if [[ -z "$page_size" ]]; then
        page_size=$(sysctl -n hw.pagesize 2>/dev/null || true)
    fi
    if [[ "$page_size" =~ ^[0-9]+$ ]] && (( page_size > 0 )); then
        vm=$(vm_stat 2>/dev/null | awk -v ps="$page_size" '
            /Pages free/        { gsub(/\./, "", $3); free = $3; found=1 }
            /Pages speculative/ { gsub(/\./, "", $3); spec = $3 }
            /Pages purgeable/   { gsub(/\./, "", $3); purg = $3 }
            /Pages inactive/    { gsub(/\./, "", $3); inact = $3 }
            END { if (!found) exit 1; printf "%.0f\n", (free + spec + purg + 0.5 * inact) * ps }
        ' || true)
        if ! [[ "$vm" =~ ^[0-9]+$ ]] || (( vm <= 0 )); then
            vm=""
        fi
    fi
    # Take the conservative minimum so memory_pressure file-cache optimism
    # cannot mask low free/reclaimable pages under swap or compressor pressure.
    if [[ -n "$mp" && -n "$vm" ]]; then
        if (( vm < mp )); then echo "$vm"; else echo "$mp"; fi
        return 0
    elif [[ -n "$vm" ]]; then
        echo "$vm"
        return 0
    elif [[ -n "$mp" ]]; then
        echo "$mp"
        return 0
    fi
    return 1
}

linux_available_bytes() {
    [[ -r /proc/meminfo ]] || return 1
    awk '
        /^MemAvailable:/ { print $2 * 1024; found=1; exit }
        END              { if (!found) exit 1 }
    ' /proc/meminfo
}

available_bytes() {
    case "$OS" in
        macos) mac_available_bytes ;;
        linux) linux_available_bytes ;;
        *)     return 1 ;;
    esac
}

system_load_1m() {
    case "$OS" in
        macos)
            sysctl -n vm.loadavg 2>/dev/null | awk '
                {
                    for (i = 1; i <= NF; i++) {
                        if ($i ~ /^[0-9]+(\.[0-9]+)?$/) {
                            print $i
                            exit
                        }
                    }
                }
            '
            ;;
        linux)
            [[ -r /proc/loadavg ]] && awk '{ print $1; exit }' /proc/loadavg
            ;;
        *)
            return 1
            ;;
    esac
}

memory_pressure_tier() {
    case "$OS" in
        macos)
            local lvl=""
            lvl=$(sysctl -n kern.memorystatus_vm_pressure_level 2>/dev/null || true)
            if [[ "$lvl" =~ ^[0-9]+$ ]]; then
                if (( lvl >= 4 )); then echo "critical"
                elif (( lvl >= 2 )); then echo "warn"
                else echo "normal"
                fi
                return 0
            fi
            echo "normal"
            ;;
        linux)
            if [[ -r /proc/pressure/memory ]]; then
                awk '
                    /^some / { for (i=2; i<=NF; i++) if ($i ~ /^avg10=/) { split($i, a, "="); some = a[2] + 0 } }
                    /^full / { for (i=2; i<=NF; i++) if ($i ~ /^avg10=/) { split($i, a, "="); full = a[2] + 0 } }
                    END {
                        if (full >= 10.0 || some >= 40.0) print "critical"
                        else if (some >= 10.0) print "warn"
                        else print "normal"
                    }
                ' /proc/pressure/memory
                return 0
            fi
            echo "normal"
            ;;
        *)
            echo "normal"
            ;;
    esac
}

swap_usage_gb() {
    case "$OS" in
        macos)
            sysctl -n vm.swapusage 2>/dev/null | awk '
                function to_gb(val,    unit, num) {
                    unit = substr(val, length(val), 1)
                    num = val + 0
                    if (unit == "G") return num
                    if (unit == "M") return num / 1024.0
                    if (unit == "K") return num / (1024.0 * 1024.0)
                    return num / (1024.0 * 1024.0 * 1024.0)
                }
                {
                    for (i = 1; i <= NF; i++) {
                        if ($i == "total" && $(i+1) == "=") total = to_gb($(i+2))
                        if ($i == "used"  && $(i+1) == "=") used  = to_gb($(i+2))
                    }
                }
                END {
                    if (total > 0) printf "%.2f %.2f\n", used, total
                }
            '
            ;;
        linux)
            [[ -r /proc/meminfo ]] || return 1
            awk '
                /^SwapTotal:/ { total = $2 / (1024.0 * 1024.0) }
                /^SwapFree:/  { free  = $2 / (1024.0 * 1024.0) }
                END {
                    if (total > 0) {
                        used = total - free
                        if (used < 0) used = 0
                        printf "%.2f %.2f\n", used, total
                    }
                }
            ' /proc/meminfo
            ;;
        *)
            return 1
            ;;
    esac
}

# Acquire machine-wide local serialization lock unless in CI, opted out, or nested.
acquire_local_lock() {
    if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" || "$TEST_SH_ALLOW_CONCURRENT" == "1" ]]; then
        return 0
    fi
    if [[ -n "${OPENVAX_TEST_LOCK_OWNER:-}" ]] && kill -0 "${OPENVAX_TEST_LOCK_OWNER}" 2>/dev/null; then
        return 0
    fi
    exec 9>>"$OPENVAX_TEST_LOCK_FILE"
    "$PYTHON" -c '
import fcntl, os, sys, time
lock_path, repo, owner = sys.argv[1], sys.argv[2], sys.argv[3]
fd = 9
try:
    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    try:
        with open(lock_path, "r", errors="replace") as f:
            holder = f.read().strip() or "unknown"
    except OSError:
        holder = "unknown"
    sys.stderr.write(f"[test.sh] waiting for active local test run ({holder})...\n")
    sys.stderr.flush()
    fcntl.flock(fd, fcntl.LOCK_EX)
os.ftruncate(fd, 0)
os.lseek(fd, 0, os.SEEK_SET)
now = time.strftime("%H:%M:%S")
os.write(fd, f"pid={owner} repo={repo} started={now}\n".encode())
' "$OPENVAX_TEST_LOCK_FILE" "isovar" "$$" 2>&1 || return $?
    export OPENVAX_TEST_LOCK_OWNER="$$"
}

acquire_local_lock

# Memory and load may have changed while waiting for another suite.
CPUS=$(cpu_count)
if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" ]]; then
    CPU_CAP=$CPUS
else
    CPU_CAP=$(cpu_cap "$CPUS")
fi

avail=""
if avail=$(available_bytes 2>/dev/null) && [[ -n "$avail" ]]; then
    MEM_CAP=$(awk -v b="$avail" -v g="$PER_WORKER_GB" -v r="$RAM_RESERVE_GB" 'BEGIN {
        usable = b / 1024^3 - r
        n = int(usable / g)
        if (n < 1) n = 1
        print n
    }')
    AVAIL_GB=$(awk -v b="$avail" 'BEGIN { printf "%.1f", b / 1024^3 }')
    mem_note="ram_free=${AVAIL_GB}GB reserve=${RAM_RESERVE_GB}GB mem_cap=${MEM_CAP}"
else
    MEM_CAP=1
    mem_note="ram_free=? (probe unavailable) mem_cap=1-safe-fallback"
fi

if (( CPU_CAP < MEM_CAP )); then WORKERS=$CPU_CAP; else WORKERS=$MEM_CAP; fi

strain_note=""
if [[ -z "${CI:-}" && -z "${GITHUB_ACTIONS:-}" && "$TEST_SH_IGNORE_STRAIN" != "1" ]]; then
    load_1m=$(system_load_1m 2>/dev/null || true)
    if [[ "$load_1m" =~ ^[0-9]+(\.[0-9]+)?$ ]]; then
        LOAD_CAP=$(awk -v c="$CPUS" -v l="$load_1m" -v cap="$CPU_CAP" 'BEGIN {
            if (l <= 0.5 * c) {
                print cap
            } else {
                n = int(c - l + 0.5)
                if (n < 1) n = 1
                print n
            }
        }')
        if (( LOAD_CAP < WORKERS )); then WORKERS=$LOAD_CAP; fi
        strain_note="${strain_note} load_1m=${load_1m} load_cap=${LOAD_CAP}"
    fi

    PRESSURE=$(memory_pressure_tier 2>/dev/null || echo "normal")
    if [[ "$PRESSURE" == "critical" ]]; then
        WORKERS=1
        strain_note="${strain_note} pressure=critical"
    elif [[ "$PRESSURE" == "warn" ]]; then
        WORKERS=$(( WORKERS / 2 ))
        if (( WORKERS < 1 )); then WORKERS=1; fi
        strain_note="${strain_note} pressure=warn"
    fi

    swap_info=$(swap_usage_gb 2>/dev/null || true)
    if [[ -n "$swap_info" ]]; then
        SWAP_USED_GB="${swap_info%% *}"
        SWAP_TOTAL_GB="${swap_info##* }"
        SWAP_TIER=$(awk -v u="$SWAP_USED_GB" -v t="$SWAP_TOTAL_GB" -v os="$OS" -v p="$PRESSURE" 'BEGIN {
            if (t <= 0) { print "ok"; exit }
            if (os == "macos") {
                # macOS grows dynamic swap in 1 GB increments and keeps cold pages
                # swapped out even with abundant free RAM and normal pressure (#1096).
                if (u >= 12.0 || (p != "normal" && u >= 4.0)) print "critical"
                else if (u >= 8.0 || (p != "normal" && u >= 2.0)) print "elevated"
                else print "ok"
                exit
            }
            r = u / t
            if ((u >= 4.0 && r >= 0.75) || (u >= 8.0 && r >= 0.50)) print "critical"
            else if (u >= 2.0 && r >= 0.50) print "elevated"
            else print "ok"
        }')
        if [[ "$SWAP_TIER" == "critical" ]]; then
            WORKERS=1
        elif [[ "$SWAP_TIER" == "elevated" ]]; then
            WORKERS=$(( WORKERS / 2 ))
            if (( WORKERS < 1 )); then WORKERS=1; fi
        fi
        strain_note="${strain_note} swap=${SWAP_USED_GB}/${SWAP_TOTAL_GB}GB(${SWAP_TIER})"
    fi
fi

if (( TEST_SH_MAX > 0 && WORKERS > TEST_SH_MAX )); then WORKERS=$TEST_SH_MAX; fi
if (( WORKERS < TEST_SH_MIN )); then WORKERS=$TEST_SH_MIN; fi

# Guard against unsafe caller -n / --numprocesses overrides.
CALLER_N=""
check_n_arg() {
    local val="$1"
    if [[ "$val" =~ ^[0-9]+$ ]]; then
        if (( val > WORKERS )); then
            log "refusing -n ${val}: exceeds safe cap workers=${WORKERS} (omit -n or pass -n 0..${WORKERS})"
            exit 64
        fi
        CALLER_N="$val"
    else
        log "refusing -n ${val}: use test.sh's safe cap (workers=${WORKERS}) or pass -n 0..${WORKERS}"
        exit 64
    fi
}

parse_args=("$@")
if [[ -n "${PYTEST_ADDOPTS:-}" ]]; then
    # shellcheck disable=SC2206
    parse_args+=(${PYTEST_ADDOPTS})
fi
i=0
while (( i < ${#parse_args[@]} )); do
    arg="${parse_args[$i]}"
    case "$arg" in
        -n|--numprocesses)
            i=$(( i + 1 ))
            if (( i < ${#parse_args[@]} )); then
                check_n_arg "${parse_args[$i]}"
            fi
            ;;
        -n*)
            check_n_arg "${arg#-n}"
            ;;
        --numprocesses=*)
            check_n_arg "${arg#--numprocesses=}"
            ;;
    esac
    i=$(( i + 1 ))
done

COV_FLAGS=(--cov=isovar/ --cov-report=term-missing)
case " $* ${PYTEST_ADDOPTS:-} " in
    *" --no-cov "*)
        COV_FLAGS=()
        ;;
esac

XDIST_FLAGS=()
if "${PYTHON}" -c "import xdist" 2>/dev/null; then
    # A single slot runs in this interpreter. Honor explicit -n overrides.
    if [[ -z "$CALLER_N" ]] && (( WORKERS > 1 )); then
        XDIST_FLAGS=(-n "$WORKERS")
    fi
    if [[ "$CALLER_N" != "0" && ( -n "$CALLER_N" || "$WORKERS" -gt 1 ) ]]; then
        # Keep fixture groups on the same worker unless the caller chose a scheduler.
        case " $* ${PYTEST_ADDOPTS:-} " in
            *" --dist="*|*" --dist "*|*" -d "*) ;;
            *) XDIST_FLAGS+=(--dist=loadfile) ;;
        esac
        case " $* ${PYTEST_ADDOPTS:-} " in
            *" --max-worker-restart"*) ;;
            *) XDIST_FLAGS+=(--max-worker-restart=0) ;;
        esac
    fi
    log "python=${PYTHON} platform=${OS} cpus=${CPUS} cpu_cap=${CPU_CAP} ${mem_note}${strain_note} per_worker=${PER_WORKER_GB}GB"
    log "workers=${CALLER_N:-$WORKERS} → exec pytest ${XDIST_FLAGS[*]} ${COV_FLAGS[*]} tests $*"
else
    log "python=${PYTHON} platform=${OS} cpus=${CPUS} (pytest-xdist not installed; running serial)"
    log "→ exec pytest ${COV_FLAGS[*]} tests $*"
fi

exec "${PYTHON}" -m pytest \
    "${XDIST_FLAGS[@]}" "${COV_FLAGS[@]}" tests "$@"
