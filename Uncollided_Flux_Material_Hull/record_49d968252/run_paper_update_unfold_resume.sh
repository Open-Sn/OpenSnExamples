#!/bin/bash
# Resume of run_paper_update_unfold.sh: the first run stopped after 196 of 245 cases at 05:43 on
# 2026-12-07 when the Claude Code session that launched it ended. Times the 49 cases left
# (paper_update_unfold_remaining.txt) into the same tag; timing.jsonl is appended.
source /etc/profile.d/modules.sh
module purge; module load opensn/oneapi/2026.2.0
cd "$(dirname "$0")"
W=~/repo/opensn-hull-unfold
HEAD=$(git -C $W log -1 --format=%h)
EXE=$W/build-oneapi/python/opensn
TAG=paper_update_${HEAD}_oneapi
echo "=== resume $(date +%F\ %T) $TAG $(uptime)"
python3 -I idle_timing.py --exe $EXE --tag $TAG $(cat paper_update_unfold_remaining.txt)
echo "=== done $(date +%F\ %T) $(uptime)"
