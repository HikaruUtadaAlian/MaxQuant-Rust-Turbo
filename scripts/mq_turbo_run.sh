#!/usr/bin/env bash
set -euo pipefail

# MaxQuant v2.7.x Turbo & Multi-Concurrency Launcher (Zero Core Algorithm Change)
#
# Usage:
#   Single-node Turbo (fulab / local Linux / 1 Slurm node):
#     mq_turbo_run.sh <maxquant_root> <mqpar.xml> [--hook-dll /path/to/MaxQuantTurboHook.dll] [--stock]
#
#   Multi-node Slurm fan-out (SCNet Chengdu / Kunshan):
#     MQ_TURBO_SLURM=1 MQ_TURBO_SLURM_PART=cdhcnormal MQ_TURBO_SLURM_CPUS=1 \
#       mq_turbo_run.sh <maxquant_root> <mqpar.xml>

MQ_ROOT="${1:?usage: mq_turbo_run.sh <maxquant_root> <mqpar.xml> [--hook-dll PATH] [--stock]}"
MQPAR="${2:?usage: mq_turbo_run.sh <maxquant_root> <mqpar.xml> [--hook-dll PATH] [--stock]}"
shift 2

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
HOOK_DLL="${HOOK_DLL:-$SCRIPT_DIR/MaxQuantTurboHook/bin/Release/net8.0/MaxQuantTurboHook.dll}"
STOCK=0

while [ $# -gt 0 ]; do
  case "$1" in
    --hook-dll) HOOK_DLL="$2"; shift 2 ;;
    --stock) STOCK=1; shift ;;
    *) echo "Unknown arg: $1" >&2; exit 2 ;;
  esac
done

DOTNET="$MQ_ROOT/dotnet8/dotnet"
MQCMD="$MQ_ROOT/bin/MaxQuantCmd.dll"
[ -x "$DOTNET" ] || { echo "ERROR: dotnet not found at $DOTNET" >&2; exit 1; }
[ -f "$MQCMD" ] || { echo "ERROR: MaxQuantCmd.dll not found at $MQCMD" >&2; exit 1; }

export PATH="$MQ_ROOT/dotnet8:$PATH"
export DOTNET_ROOT="$MQ_ROOT/dotnet8"
export DOTNET_CLI_TELEMETRY_OPTOUT=1

if [ "$STOCK" -eq 0 ]; then
  # MaxQuant spawns N separate MaxQuantTask processes; unbounded Server GC on high-core
  # hosts (e.g. 112 cores) spawns N_cores GC heaps/threads PER worker process and causes
  # catastrophic cross-NUMA rendezvous stalls. Default to Workstation GC (1 GC thread/proc);
  # if Server GC is explicitly opted in, cap DOTNET_GCHeapCount (hex) to 2 heaps/process.
  export DOTNET_gcServer="${DOTNET_gcServer:-0}"
  if [ "$DOTNET_gcServer" = "1" ]; then
    export DOTNET_GCHeapCount="${DOTNET_GCHeapCount:-2}"
  fi
  export DOTNET_TieredPGO="${DOTNET_TieredPGO:-1}"
  export DOTNET_TC_QuickJitForLoops="${DOTNET_TC_QuickJitForLoops:-1}"
  export DOTNET_ThreadPool_UnfairSemaphoreSpinLimit="${DOTNET_ThreadPool_UnfairSemaphoreSpinLimit:-0}"
  export MQ_TURBO="${MQ_TURBO:-1}"
  export MQ_TURBO_WORKSTEAL="${MQ_TURBO_WORKSTEAL:-1}"
  export MQ_TURBO_LOCKFREE_READ="${MQ_TURBO_LOCKFREE_READ:-0}"
  export MQ_TURBO_POLL_MS="${MQ_TURBO_POLL_MS:-50}"
  export MQ3_SCORE="${MQ3_SCORE:-1}"
  export MQ3_FINISH="${MQ3_FINISH:-1}"
  export MQ3_CURSOR="${MQ3_CURSOR:-1}"
  export MQ3_SCRATCH="${MQ3_SCRATCH:-1}"
  export MQ_RUST="${MQ_RUST:-1}"
  export MQ_TURBO_DOTNET="$DOTNET"
  if [ -f "$HOOK_DLL" ]; then
    export DOTNET_STARTUP_HOOKS="$HOOK_DLL"
  else
    echo "[MQ-Turbo] WARN: hook dll not found at $HOOK_DLL; running with .NET 8 DynamicPGO only" >&2
  fi
else
  unset DOTNET_STARTUP_HOOKS || true
  export MQ_TURBO=0
fi

exec "$DOTNET" "$MQCMD" "$MQPAR"
