#!/usr/bin/env bash
# Counts of the work of the searches of the material hull (tests per path, entries of the
# direction tables): the cases of the paper, run with the statistics of the tracer.
#
# usage: OPENSN_SRC=<OpenSn source tree> OPENSN=<executable> ./run_counts.sh
#
# The counts do not depend on the machine; the times written with them were taken with the
# statistics on and are not used. Output: ../data/search_counts_<commit>/ and, not tracked,
# $HULL_RUNS/search_counts_<commit>/. Environment: as run_campaign.sh.
set -u
cd "$(dirname "${BASH_SOURCE[0]}")"
python="${PYTHON:-python3}"
: "${OPENSN_SRC:?set OPENSN_SRC to the OpenSn source tree}"
export OPENSN_SRC OPENSN="${OPENSN:-$OPENSN_SRC/build/python/opensn}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SD=source_directions
failed=0

counts() {  # ranks threads, then lines "problems | configs" on standard input
  local ranks=$1 threads=$2 problems configs
  while IFS='|' read -r problems configs; do
    "$python" run_search_campaign.py --mode counts --ranks "$ranks" --threads "$threads" \
      --problems $problems --configs $configs < /dev/null || failed=1
  done
}

counts 1 1 <<E
corner_coarse corner_fine corner_xfine corner_polyhedra | segment ${SD}_64 ${SD}_128 ${SD}_256 ${SD}_512
corner_xfine | segment_leaf1 segment_leaf16
inside_source_region_xfine inside_duct_xfine inside_shield_xfine | segment ${SD}_128 ${SD}_256
corner_xfine_B gauss8_xfine_B corner_fine_B | segment ${SD}_128 ${SD}_256
E
counts 16 1 <<E
blocks_b24 blocks_b3 blocks_b1 blocks_b0 chamber_h10 | segment ${SD}_64 ${SD}_128 ${SD}_256 ${SD}_1024
chamber_h10p5 chamber_h10p3 | segment ${SD}_128
E
counts 8 1 <<E
corner_xfine gauss8_xfine gauss8_reflecting_fine gauss8_reflecting_xfine | segment ${SD}_128 ${SD}_256
E
for pair in "1 4" "4 1" "4 2"; do
  set -- $pair
  counts "$1" "$2" <<E
corner_xfine | segment ${SD}_128 ${SD}_256
E
done
for problem in corner_fine corner_xfine; do
  "$python" cells_by_position.py "$problem" --configs segment ${SD}_128 ${SD}_256 > /dev/null || failed=1
done
"$python" show_counts.py
echo "$(date '+%F %T') search counts done; failed: $failed"
exit $failed
