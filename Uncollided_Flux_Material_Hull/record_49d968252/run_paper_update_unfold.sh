#!/bin/bash
# Paper timing campaign with the build of ~/repo/opensn-hull-unfold (49d968252: whole triangular hull
# faces, image sources traced in the unfolded hull, retry fix, on top of the PR 6-9 stack). Every
# case timed in the 2026-12-05 campaign (idle_timing_69368cfcc_oneapi + paper_update_69368cfcc_oneapi),
# three repetitions, shortest first. Starts when the Kobayashi production has finished, so the
# machine is idle. Builds and test suites pause it with ../PAUSE_TIMING (see idle_timing.py).
source /etc/profile.d/modules.sh
module purge; module load opensn/oneapi/2026.2.0
cd "$(dirname "$0")"
while pgrep -u "$USER" -f run_kobayashi3_real.sh >/dev/null; do sleep 60; done
W=~/repo/opensn-hull-unfold
HEAD=$(git -C $W log -1 --format=%h)
EXE=$W/build-oneapi/python/opensn
TAG=paper_update_${HEAD}_oneapi
echo "=== start $(date +%F\ %T) $TAG $(uptime)"
python3 -I idle_timing.py --exe $EXE --tag $TAG $(cat paper_update_unfold_cases.txt)
echo "=== done $(date +%F\ %T) $(uptime)"
