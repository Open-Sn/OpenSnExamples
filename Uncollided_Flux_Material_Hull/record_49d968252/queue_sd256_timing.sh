#!/bin/bash
# The 27 searches with 256 direction bins of paper_update_unfold_missing.txt, which
# queue_missing_timing.sh could not run (idle_timing.py looked only for 42fea7481 records; the
# paper ran these at e4c7cccf9). Three repetitions each, same tag; then the timing tables of the
# paper update are regenerated (~/repo/hull-paper-update/timing/run_timing_tables_after.sh).
# Added 2026-12-07. Log: ../paper_runs/paper_update_unfold_sd256.log.
source /etc/profile.d/modules.sh
module purge; module load opensn/oneapi/2026.2.0
cd "$(dirname "$0")"
EXE=~/repo/opensn-hull-unfold/build-oneapi/python/opensn
TAG=paper_update_49d968252_oneapi
echo "=== start $(date +%F\ %T) $(uptime)"
python3 -I idle_timing.py --exe $EXE --tag $TAG $(cat paper_update_unfold_missing_sd256.txt)
echo "=== done $(date +%F\ %T) $(uptime)"
~/repo/hull-paper-update/timing/run_timing_tables_after.sh >> ~/repo/hull-paper-update/timing/after.log 2>&1
