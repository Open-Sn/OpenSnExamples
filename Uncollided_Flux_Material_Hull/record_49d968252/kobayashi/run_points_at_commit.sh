#!/bin/bash
# Kobayashi problem 3, case i, with the cube represented by point sources (variants TH, TU), run
# with a chosen executable as the production runs k3r_<mesh>_n<n>_<variant> (32 processes, one
# thread each, -bind-to core) and timed as the runs of run_volumetric_threshold.sh, so that the
# time can be compared with the volumetric source of the same executable (2026-12-21).
#
# usage: EXE=/path/to/opensn run_points_at_commit.sh CASE MESH N VARIANT
#   CASE     name of the case; its files go to runs/points_vs_volumetric/CASE/MESH/
#   MESH     T1, T2 or T3 (T3 is T2r in the paper)
#   N        point sources per direction (the sources file of the production runs is used)
#   VARIANT  TH or TU (TH without the conservation correction)
# Environment: EXE (required), NP (default 32), IDLE_SAMPLES (default 3), IDLE_ATTEMPTS.
# Before the run the script waits until other processes use less than 0.5 processor, in
# IDLE_SAMPLES consecutive samples; it records the mean number of processors in use during the
# run (busy_processors_during): above NP + 0.5 the machine was shared and the time is not a
# timing. The VTU files of the production runs are not written (vtu=0); they are written after
# the solver and are not part of its time.
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(dirname "$(dirname "$HERE")")
: "${EXE:?set EXE to the opensn executable}"
MESHDIR=$HOME/repo/opensn-hull-final-campaign/test/assets/mesh/kobayashi
declare -A MESH=([T1]=kobayashi_dog_leg.msh [T2]=kobayashi_dog_leg_fine.msh [T3]=kobayashi_dog_leg_xfine.msh)
case=$1; mesh=$2; n=$3; variant=$4
NP=${NP:-32}
src=$HERE/runs/real/sources/${mesh}_n$n.json
[[ -s $src ]] || { echo "missing $src" >&2; exit 1; }
[[ -x $EXE ]] || { echo "missing $EXE" >&2; exit 1; }
dir=$REPO/runs/points_vs_volumetric/$case/$mesh
name=k3r_${mesh}_n${n}_${variant}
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
    idle=$((idle + 1)); [[ $idle -ge ${IDLE_SAMPLES:-3} ]] && break; sleep 5; continue
  fi
  idle=0
  (( attempt % 30 == 1 )) && echo "$(date '+%F %T') waiting: $b processors in use"
  sleep 10
done
[[ $idle -ge ${IDLE_SAMPLES:-3} ]] || { echo "the machine did not become idle: not started" >&2; exit 2; }
stat() { awk 'NR==1{t=0; for(i=2;i<=8;i++) t+=$i; print t, $5+$6}' /proc/stat; }
commit=$(git -C "$(dirname "$(dirname "$(dirname "$EXE")")")" log -1 --format=%h 2>/dev/null || echo unknown)
cmd=(mpiexec -n "$NP" -bind-to core "$EXE" -i "$HERE/kobayashi3_real.py" --suppress-color
     --py "mesh_file=\"$MESHDIR/${MESH[$mesh]}\"" --py "prefix=\"$name\""
     --py "mode=\"uncollided\"" --py "variant=\"$variant\"" --py "sources_file=\"$src\""
     --py "vtu=0" --py "slices=1")
echo "$(date '+%F %T') start $case ($mesh, n $n, $variant, np $NP, $commit), busy before $b"
t0=$(date +%s.%N); read total0 idle0 < <(stat)
(cd "$dir" && env OPENSN_NUM_THREADS=1 "${cmd[@]}" > "$name.log" 2>&1)
rc=$?
wall=$(echo "$(date +%s.%N) - $t0" | bc); read total1 idle1 < <(stat)
during=$(awk "BEGIN{printf \"%.2f\", $(nproc) * (1 - ($idle1 - $idle0) / ($total1 - $total0))}")
solver=$(grep -h "SolverExecuteSeconds" "$dir/$name.log" | tail -1 | cut -d= -f2)
mem=$(grep -h "Total peak host memory usage" "$dir/$name.log" | tail -1 | awk '{print $(NF-1)}')
echo "{\"case\": \"$case\", \"mesh\": \"$mesh\", \"n\": $n, \"variant\": \"$variant\", \"ranks\": $NP, \"threads\": 1, \"rc\": $rc, \"opensn_commit\": \"$commit\", \"executable\": \"$EXE\", \"executable_modified\": \"$(date -r "$(dirname "$(dirname "$EXE")")/libopensn.so.1" +%FT%T)\", \"solver_seconds\": ${solver:-null}, \"wall_seconds\": $wall, \"peak_memory_gb\": \"${mem:-}\", \"busy_processors_before\": $b, \"busy_processors_during\": $during, \"command\": \"${cmd[*]//\"/\\\"}\", \"finished\": \"$(date +%FT%T)\"}" >> "$REPO/runs/points_vs_volumetric/runs.jsonl"
echo "$(date '+%F %T') end   $case rc=$rc solver=${solver:-?} s wall=${wall} s peak=${mem:-?} GB busy during $during"
exit $rc
