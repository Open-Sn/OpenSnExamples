#!/bin/bash
# SW of the real Kobayashi problem 3 on the mesh T3 (T2r in the paper) with 6^3 and 8^3 point
# sources: the two runs that the production skipped (SKIP_SW_T3_LARGE=1). Everything else is
# that of the SW runs with n = 2, 3, 4: the driver run_kobayashi3_real.sh, the input
# kobayashi3_real.py, the executable of OpenSn 49d968252, the mesh, the source files, one
# process with 32 threads. The driver then makes the collided 16x32 solve of each (32 processes,
# under a minute each).
#
# Expected: about 3 h (n = 6) and 7 h (n = 8) on a machine used by nothing else; allow 12 h.
# The existing runs give 48 to 51 s per point source (387, 1373 and 3122 s for 8, 27, 64).
#
#   nohup setsid ./run_sw_T3_large.sh > /dev/null 2>&1 &    start, detached from the terminal
#   DRY_RUN=1 ./run_sw_T3_large.sh                           print the commands only
#   FORCE=1 ./run_sw_T3_large.sh                             start although the machine is loaded
#   NS="2 6 8" ./run_sw_T3_large.sh                          also n = 2 (8 point sources), a run
#                                                            that exists (387 s), as a control
#   NT=8 ...                                                 threads of the SW runs (default 32)
#
# Restartable: a run whose result file exists is skipped. Results: runs/real/T3/ (not tracked).
# Log: runs/real/driver_sw_T3_large.log; one line per run in runs/real/runs.jsonl.
set -u
cd "$(dirname "$0")"
BUILD=$HOME/repo/opensn-hull-unfold/build-oneapi
EXE=$BUILD/python/opensn
NS=${NS:-"6 8"}
LOG=runs/real/driver_sw_T3_large.log
DRY_RUN=${DRY_RUN:-0}
FORCE=${FORCE:-0}
MAX_LOAD=${MAX_LOAD:-2.0}

fail() { echo "run_sw_T3_large.sh: $*" >&2; exit 1; }

[[ -x $EXE ]] || fail "missing executable $EXE"
commit=$(git -C "$HOME/repo/opensn-hull-unfold" log -1 --format=%h 2>/dev/null)
[[ $commit == 49d968252 ]] || fail "the tree of the executable is at '$commit', not 49d968252"
# The results of the paper are those of the Intel oneAPI build (icpx 2026.2.0, Release); a gcc
# build gives other times.
grep -q '^CMAKE_CXX_COMPILER:FILEPATH=.*/oneapi/2026.2.0/.*/icpx$' "$BUILD/CMakeCache.txt" ||
  fail "$BUILD was not configured with icpx of oneAPI 2026.2.0"
grep -q '^CMAKE_BUILD_TYPE:STRING=Release$' "$BUILD/CMakeCache.txt" || fail "$BUILD is not a Release build"

# The source files of the production runs (copied from the production tree).
check_sum() {  # file sha256
  [[ -s $1 ]] || fail "missing $1"
  [[ $(sha256sum "$1" | cut -d' ' -f1) == "$2" ]] || fail "$1 is not the file of the production"
}
declare -A SUM=(
  [2]=7e748f83d4773ce14e4987febb4969f59d167979b7f6ba420e39be4c47427a44
  [3]=b37def12d07a743fae26dff86eb71baab39cc11f2273222324199990315f41e3
  [4]=0dda2a1d78c5585e866ab42a8690f707b41411cc11650555f8f1603f5e744d23
  [6]=ab346bb2b49d7f6078cf73a90c7afc7d9c6439eef14c10c5ae91a583aa6324a7
  [8]=fad75f2fdc080fd095969059be2bb5dee6160487a9eecdf49141bd0d55836193)
for n in $NS; do
  [[ -n ${SUM[$n]:-} ]] || fail "no source file is known for n = $n"
  check_sum runs/real/sources/T3_n$n.json "${SUM[$n]}"
done

export SKIP_SW_T3_LARGE=0 MESHES=T3 NS VARIANTS=SW VOLUMETRIC=0 EXE DRY_RUN

if [[ $DRY_RUN == 1 ]]; then
  ./run_kobayashi3_real.sh
  exit $?
fi

load=$(cut -d' ' -f1 /proc/loadavg)
if [[ $FORCE != 1 ]] && awk -v l="$load" -v m="$MAX_LOAD" 'BEGIN { exit !(l > m) }'; then
  fail "the load of the machine is $load (limit $MAX_LOAD): not starting. FORCE=1 overrides."
fi

mkdir -p runs/real
{
  echo "=== start $(date +%F\ %T) $(uptime)"
  ./run_kobayashi3_real.sh
  echo "=== end $(date +%F\ %T) rc=$? $(uptime)"
} >> "$LOG" 2>&1
