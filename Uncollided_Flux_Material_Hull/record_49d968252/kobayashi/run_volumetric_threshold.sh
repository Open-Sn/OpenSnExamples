#!/bin/bash
# Study of the switch of the angular quadrature of the volumetric source (2026-12-20):
# Kobayashi problem 3, case i, the cube as a volumetric source (variant TV), as the production
# run k3r_T3_TV (32 processes, one thread each, -bind-to core) but with the executable of
# ~/repo/opensn-hull-diag (49d968252 + the study switches, all off by default).
#
# usage: run_volumetric_threshold.sh CASE MESH [NAME=VALUE ...] [-- --py name=value ...]
#   CASE   name of the case; its files go to runs/volumetric_threshold/CASE/MESH/k3r_MESH_TV.*
#   NAME=VALUE  environment of the run: OPENSN_VOL_ALPHA, OPENSN_VOL_BOX, OPENSN_VOL_STATS,
#               OPENSN_VOL_QP_FILE, NP (default 32), NT (default 1)
# Before the run the script waits until other processes use less than 0.5 processor, in
# IDLE_SAMPLES consecutive samples 10 s apart (default 1). It records the mean number of
# processors in use during the run (busy_processors_during): above NP x NT + 0.5 the machine
# was shared and the time is not a timing.
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(dirname "$(dirname "$HERE")")
EXE=${EXE:-$HOME/repo/opensn-hull-diag/build-oneapi/python/opensn}
MESHDIR=$HOME/repo/opensn-hull-final-campaign/test/assets/mesh/kobayashi
declare -A MESH=([T1]=kobayashi_dog_leg.msh [T2]=kobayashi_dog_leg_fine.msh [T3]=kobayashi_dog_leg_xfine.msh)
case=$1; mesh=$2; shift 2
NP=32; NT=1; envs=(); extra=()
while [[ $# -gt 0 && $1 != -- ]]; do
  [[ $1 == NP=* ]] && NP=${1#NP=}
  [[ $1 == NT=* ]] && NT=${1#NT=}
  [[ $1 == OPENSN_* ]] && envs+=("$1")
  shift
done
[[ $1 == -- ]] && { shift; extra=("$@"); }
dir=$REPO/runs/volumetric_threshold/$case/$mesh
name=k3r_${mesh}_TV
if [[ -s $dir/${name}_case_i.json ]]; then echo "done already: $case"; exit 0; fi
mkdir -p "$dir"
source /etc/profile.d/modules.sh; module purge; module load opensn/oneapi/2026.2.0
busy() { python3 -I -c "
import time
def read():
    v=[int(x) for x in open('/proc/stat').readline().split()[1:8]]; return sum(v), v[3]+v[4]
a=read(); time.sleep(5); b=read()
import os
print(f'{os.cpu_count()*(1-(b[1]-a[1])/(b[0]-a[0])):.2f}')"; }
idle=0
for attempt in $(seq 1 ${IDLE_ATTEMPTS:-360}); do
  b=$(busy)
  if awk "BEGIN{exit !($b < 0.5)}"; then
    idle=$((idle + 1)); [[ $idle -ge ${IDLE_SAMPLES:-1} ]] && break; sleep 5; continue
  fi
  idle=0
  (( attempt % 30 == 1 )) && echo "$(date '+%F %T') waiting: $b processors in use"
  sleep 10
done
stat() { awk 'NR==1{t=0; for(i=2;i<=8;i++) t+=$i; print t, $5+$6}' /proc/stat; }
bind="-bind-to core"; [[ $NT -gt 1 ]] && bind="-bind-to core:$NT"
cmd=(mpiexec -n "$NP" $bind "$EXE" -i "$HERE/kobayashi3_real.py" --suppress-color
     --py "mesh_file=\"$MESHDIR/${MESH[$mesh]}\"" --py "prefix=\"$name\""
     --py "mode=\"uncollided\"" --py "variant=\"TV\"" --py "vtu=0" --py "slices=1" "${extra[@]}")
echo "$(date '+%F %T') start $case ($mesh, np $NP, nt $NT, ${envs[*]:-production settings}), busy before $b"
t0=$(date +%s.%N); read total0 idle0 < <(stat)
(cd "$dir" && env OPENSN_NUM_THREADS=$NT "${envs[@]}" "${cmd[@]}" > "$name.log" 2>&1)
rc=$?
wall=$(echo "$(date +%s.%N) - $t0" | bc); read total1 idle1 < <(stat)
during=$(awk "BEGIN{printf \"%.2f\", $(nproc) * (1 - ($idle1 - $idle0) / ($total1 - $total0))}")
solver=$(grep -h "SolverExecuteSeconds" "$dir/$name.log" | tail -1 | cut -d= -f2)
mem=$(grep -h "Total peak host memory usage" "$dir/$name.log" | tail -1 | awk '{print $(NF-1)}')
echo "{\"case\": \"$case\", \"mesh\": \"$mesh\", \"ranks\": $NP, \"threads\": $NT, \"rc\": $rc, \"environment\": \"${envs[*]}\", \"extra\": \"${extra[*]//\"/\\\"}\", \"solver_seconds\": ${solver:-null}, \"wall_seconds\": $wall, \"peak_memory_gb\": \"${mem:-}\", \"busy_processors_before\": $b, \"busy_processors_during\": $during, \"command\": \"${cmd[*]//\"/\\\"}\", \"finished\": \"$(date +%FT%T)\"}" >> "$REPO/runs/volumetric_threshold/runs.jsonl"
echo "$(date '+%F %T') end   $case rc=$rc solver=${solver:-?} s wall=${wall} s peak=${mem:-?} GB busy during $during"
exit $rc
