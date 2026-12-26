#!/bin/bash
# The homogeneous cube (34 cases, untimed in the paper: one run each) with 49d968252, so that
# every table of the paper comes from one build (owner's request 2026-12-07). Same tag as the
# timing campaign; appends to timing.jsonl. Log: ../paper_runs/paper_update_cube.log.
source /etc/profile.d/modules.sh
module purge; module load opensn/oneapi/2026.2.0
cd "$(dirname "$0")"
EXE=~/repo/opensn-hull-unfold/build-oneapi/python/opensn
TAG=paper_update_49d968252_oneapi
echo "=== start $(date +%F\ %T) $(uptime)"
# Run under heavy.sh, which creates PAUSE_TIMING: this run is that job.
IDLE_TIMING_NO_PAUSE=1 python3 -I idle_timing.py --exe $EXE --tag $TAG $(cat paper_update_cube_cases.txt)
echo "=== done $(date +%F\ %T) $(uptime)"
