#!/usr/bin/env bash
# Runs every case of the campaign once and records how each run was made.
#
# usage: OPENSN_SRC=<OpenSn source tree> OPENSN=<opensn executable> ./run_campaign.sh [SET ...]
#
#   OPENSN_SRC   source tree of OpenSn; its commit is recorded with every case and the dog-leg
#                meshes of its test suite are read from it
#   OPENSN       the executable (default: $OPENSN_SRC/build/python/opensn)
#   HULL_RUNS    folder that receives the raw runs (default: runs/ here; several tens of GB)
#   HULL_MESHES  folder of the generated meshes (default: meshes/ here)
#   PYTHON       Python with numpy and h5py (default: python3)
#   HULL_REPEAT  runs of each timed case (default 1); the shortest is kept
#   HULL_WAIT    1: before each run of a timed case, wait until other processes use less than
#                one processor, and repeat a run that was disturbed, up to three times the
#                number of runs asked for (default 0: do not wait)
#
# By default each case runs once, without waiting for a quiet machine. The processors used by
# other processes during each run are recorded with it, so that a time taken on a busy machine
# can be told from one taken on a quiet machine. A set whose case fails stops there; the next
# set still runs. Sets that are already complete are skipped (campaign.py --redo runs them
# again). The data of OpenSn 51815830b in data/ were made with HULL_REPEAT=2 HULL_WAIT=1.
set -u
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python="${PYTHON:-python3}"
: "${OPENSN_SRC:?set OPENSN_SRC to the OpenSn source tree}"
export OPENSN_SRC
export OPENSN="${OPENSN:-$OPENSN_SRC/build/python/opensn}"
export HULL_RUNS="${HULL_RUNS:-$here/runs}"
export HULL_MESHES="${HULL_MESHES:-$here/meshes}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repeat="${HULL_REPEAT:-1}"
wait="--no-wait"
[ "${HULL_WAIT:-0}" = 1 ] && wait=""

sets=("$@")
if [ ${#sets[@]} -eq 0 ]; then
  sets=(cube dogleg scaling multigroup blocks search_dogleg search_scaling search_position
        search_blocks search_chamber search_reflecting kobayashi3 nested scaling_large chamber
        chamber_walk)
fi

mkdir -p "$HULL_RUNS"
failed=()
for name in "${sets[@]}"; do
  echo "$(date '+%F %T') set $name"
  if ! "$python" "$here/scripts/campaign.py" "$name" --repeat "$repeat" $wait; then
    failed+=("$name")
    echo "$(date '+%F %T') set $name FAILED"
  fi
done
echo "$(date '+%F %T') done; failed sets: ${failed[*]:-none}"
[ ${#failed[@]} -eq 0 ]
