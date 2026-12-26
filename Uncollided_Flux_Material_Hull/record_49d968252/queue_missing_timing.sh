#!/bin/bash
# (Named so that the wait pattern of run_sn_after_timing.sh, run_paper_update|idle_timing.py, does
# not match it while it waits.) Paper timing campaign, 49d968252: the 29 cases of the paper's sets that the 245-case list left out
# (the 27 searches with 256 direction bins, timed, three repetitions; blocks_b3_A/B, accuracy only,
# one run), so that every timing table comes from one build. Starts after the campaign
# (run_paper_update_unfold_resume.sh) AND the Kobayashi discrete-ordinates runs queued after it
# (~/repo/hull-paper-update/kobayashi/run_sn_after_timing.sh) have finished. Same tag, appends to
# timing.jsonl. Added 2026-12-07 for the timing tables of the paper update.
source /etc/profile.d/modules.sh
module purge; module load opensn/oneapi/2026.2.0
cd "$(dirname "$0")"
while pgrep -u "$USER" -f 'run_paper_update_unfold_resume|run_sn_after_timing' >/dev/null; do sleep 60; done
EXE=~/repo/opensn-hull-unfold/build-oneapi/python/opensn
TAG=paper_update_49d968252_oneapi
echo "=== start $(date +%F\ %T) $(uptime)"
python3 -I idle_timing.py --exe $EXE --tag $TAG $(cat paper_update_unfold_missing.txt)
echo "=== done $(date +%F\ %T) $(uptime)"
