#!/bin/bash
# Count study of the searches of the material hull (statistics on; counts, not timings) rerun with
# the build of the paper update (~/repo/opensn-hull-unfold, 49d968252, whole triangular faces of
# the hull): the cases of data/search_counts_42fea7481 of the paper (scripts/run_final.sh of the
# paper, "counts"), without the search by cell, which the paper no longer shows. Owner's go-ahead
# 2026-12-07 ("rerun the counts after the timing").
#
# Starts when the timing campaign is over: the resumed campaign, the Kobayashi discrete-ordinates
# runs and the 29 missing cases (run_paper_update_unfold_resume, run_sn_after_timing,
# queue_missing_timing). The chains run side by side, unbound, as in the paper's campaign; the
# refined chamber meshes come after the cubes on 16 processes (peak memory).
# Output: ~/repo/hull-paper-update/timing/mirror/data/search_counts_49d968252/ (counts_*.csv,
# cells_by_position_*.csv), runs/search_counts_49d968252/ (logs, solver files), log runs/driver.log.
# The timing tables (../timing/run_timing_tables_after.sh) wait for this script.
source /etc/profile.d/modules.sh
module purge; module load opensn/oneapi/2026.2.0
cd "$(dirname "$0")"
mkdir -p runs
while pgrep -u "$USER" -f 'run_paper_update_unfold_resume|run_sn_after_timing|queue_missing_timing|idle_timing\.py' >/dev/null; do
  sleep 60
done
P=/opt/local/toolchains/2026.11/python/common-3.13.17/bin/python3
EXE=$HOME/repo/opensn-hull-unfold/build-oneapi/python/opensn
echo "=== start $(date +%F\ %T) $(uptime)"

counts() {  # ranks threads, then lines "problems | configs" on standard input
  local ranks=$1 threads=$2
  while IFS='|' read -r problems configs; do
    $P run_search_campaign.py --exe "$EXE" --mode counts --ranks "$ranks" --threads "$threads" \
      --problems $problems --configs $configs < /dev/null
  done
}
SD="source_directions"
counts 1 1 > runs/counts_np1_nt1.log 2>&1 <<E &
corner_coarse corner_fine corner_xfine corner_polyhedra | segment ${SD}_64 ${SD}_128 ${SD}_256 ${SD}_512
corner_xfine | segment_leaf1 segment_leaf16
inside_source_region_xfine inside_duct_xfine inside_shield_xfine | segment ${SD}_128 ${SD}_256
corner_xfine_B gauss8_xfine_B corner_fine_B | segment ${SD}_128 ${SD}_256
E
counts 16 1 > runs/counts_np16_nt1.log 2>&1 <<E &
blocks_b24 blocks_b3 blocks_b1 blocks_b0 chamber_h10 | segment ${SD}_64 ${SD}_128 ${SD}_256 ${SD}_1024
chamber_h10p5 chamber_h10p3 | segment ${SD}_128
E
counts 8 1 > runs/counts_np8_nt1.log 2>&1 <<E &
corner_xfine gauss8_xfine gauss8_reflecting_fine gauss8_reflecting_xfine | segment ${SD}_128 ${SD}_256
E
for pair in "1 4" "4 1" "4 2"; do
  set -- $pair
  counts "$1" "$2" > "runs/counts_np$1_nt$2.log" 2>&1 <<E &
corner_xfine | segment ${SD}_128 ${SD}_256
E
done
wait
for problem in corner_fine corner_xfine; do
  $P cells_by_position.py $problem --configs segment ${SD}_128 ${SD}_256 > /dev/null
done
echo "=== done $(date +%F\ %T) $(uptime)"
grep -l "Error\|RuntimeError" runs/counts_np*.log && echo "=== a chain stopped: see the logs above"
$P show_counts.py > runs/show_counts.txt 2>&1
exit 0
