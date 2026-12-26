#!/bin/bash
# Discrete ordinates alone (STAGES=sn of run_kobayashi3_real.sh) with the build of the production
# (~/repo/opensn-hull-unfold, 49d968252), started when the paper timing campaign has finished, then
# the tables and figures regenerated. Owner's go-ahead 2026-12-07. Log: runs/real/driver_sn.log.
cd "$(dirname "$0")"
while pgrep -u "$USER" -f 'run_paper_update|idle_timing\.py' >/dev/null; do sleep 60; done
echo "=== timing campaign over $(date +%F\ %T) $(uptime)"
STAGES=sn EXE=$HOME/repo/opensn-hull-unfold/build-oneapi/python/opensn ./run_kobayashi3_real.sh
P=/opt/local/toolchains/2026.11/python/common-3.13.17/bin/python3
$P compare_kobayashi3_real.py > /dev/null && $P paper_tables_real.py > /dev/null && $P kobayashi_figures.py > /dev/null
echo "=== tables and figures regenerated $(date +%F\ %T)"
