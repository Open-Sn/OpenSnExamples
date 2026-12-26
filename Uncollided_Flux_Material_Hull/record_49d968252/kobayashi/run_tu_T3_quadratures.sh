#!/bin/bash
# Follow-up of Section 6 (2026-12-19): case ii of the real Kobayashi problem 3 on the mesh T3
# (T2r in the paper) with the uncollided flux of TH without the conservation correction (run
# key TU), n = 2 and n = 8, and the quadratures 4x8, 8x16 and 24x96. The production has TU
# with 16x32 only. Six collided solves on 32 processes, one after the other.
#
# The command of each solve is that of the collided stage of run_kobayashi3_real.sh (same
# input, executable of OpenSn 49d968252, mesh, 32 processes bound to cores, slices=1), with
# vtu=0. The uncollided flux files are those of the production, linked and not copied:
# ~/repo/hull-paper-update/kobayashi/runs/real/T3/k3r_T3_n{2,8}_TU.h5.
#
#   DRY_RUN=1 ./run_tu_T3_quadratures.sh    print the commands only
#
# Restartable: a solve whose result file exists is skipped. Results: runs/real_tu_quadratures/T3/
# (not tracked); log runs/real_tu_quadratures/driver.log; one line per solve in runs.jsonl there.
set -u
cd "$(dirname "$0")"
HERE=$PWD
BUILD=$HOME/repo/opensn-hull-unfold/build-oneapi
EXE=$BUILD/python/opensn
PROD=$HOME/repo/hull-paper-update/kobayashi/runs/real/T3
MESHFILE=$HOME/repo/opensn-hull-final-campaign/test/assets/mesh/kobayashi/kobayashi_dog_leg_xfine.msh
OUT=$HERE/runs/real_tu_quadratures
NS=${NS:-"2 8"}
QUADS=${QUADS:-"4x8 8x16 24x96"}
NP=${NP:-32}
DRY_RUN=${DRY_RUN:-0}
MAX_LOAD=${MAX_LOAD:-2.0}

fail() { echo "run_tu_T3_quadratures.sh: $*" >&2; exit 1; }
[[ -x $EXE ]] || fail "missing executable $EXE"
commit=$(git -C "$HOME/repo/opensn-hull-unfold" log -1 --format=%h 2>/dev/null)
[[ $commit == 49d968252 ]] || fail "the tree of the executable is at '$commit', not 49d968252"
grep -q '^CMAKE_CXX_COMPILER:FILEPATH=.*/oneapi/2026.2.0/.*/icpx$' "$BUILD/CMakeCache.txt" ||
  fail "$BUILD was not configured with icpx of oneAPI 2026.2.0"
grep -q '^CMAKE_BUILD_TYPE:STRING=Release$' "$BUILD/CMakeCache.txt" || fail "$BUILD is not a Release build"
for n in $NS; do [[ -s $PROD/k3r_T3_n${n}_TU.h5 ]] || fail "missing $PROD/k3r_T3_n${n}_TU.h5"; done

source /etc/profile.d/modules.sh
module purge; module load opensn/oneapi/2026.2.0
mkdir -p "$OUT/T3"
main() {
  echo "=== start $(date +%F\ %T) $(uptime)"
  for n in $NS; do
    unc=k3r_T3_n${n}_TU
    [[ -e $OUT/T3/$unc.h5 ]] || ln -s "$PROD/$unc.h5" "$OUT/T3/$unc.h5"
    for q in $QUADS; do
      name=${unc}_ii_$q
      cmd=(mpiexec -n "$NP" -bind-to core "$EXE" -i "$HERE/kobayashi3_real.py" --suppress-color
           --py "mesh_file=\"$MESHFILE\"" --py "prefix=\"$name\"" --py "mode=\"collided\""
           --py "uncollided_file=\"$unc.h5\"" --py "n_polar=${q%x*}" --py "n_azimuthal=${q#*x}"
           --py "slices=1" --py "vtu=0")
      if [[ -s $OUT/T3/${name}_case_ii.json ]]; then echo "done already: $name"; continue; fi
      if [[ $DRY_RUN == 1 ]]; then echo "(cd $OUT/T3 && OPENSN_NUM_THREADS=1 ${cmd[*]})"; continue; fi
      load=$(cut -d' ' -f1 /proc/loadavg)
      waited=0
      while awk -v l="$load" -v m="$MAX_LOAD" 'BEGIN { exit !(l > m) }' && [[ $waited -lt 3600 ]]; do
        sleep 30; waited=$((waited + 30)); load=$(cut -d' ' -f1 /proc/loadavg)
      done
      echo "$(date +%F\ %T) start $name (np $NP), load $load"
      t0=$(date +%s.%N)
      (cd "$OUT/T3" && OPENSN_NUM_THREADS=1 "${cmd[@]}" > "$name.log" 2>&1)
      rc=$?
      wall=$(echo "$(date +%s.%N) - $t0" | bc)
      mem=$(grep -h "Total peak host memory usage" "$OUT/T3/$name.log" | tail -1 | awk '{print $(NF-1)}')
      echo "{\"name\": \"$name\", \"mesh\": \"T3\", \"ranks\": $NP, \"threads\": 1, \"rc\": $rc, \"wall_seconds\": $wall, \"peak_memory_gb\": \"${mem:-}\", \"opensn_commit\": \"$commit\", \"finished\": \"$(date +%FT%T)\", \"host_load_before\": \"$load\"}" >> "$OUT/runs.jsonl"
      echo "$(date +%F\ %T) end   $name rc=$rc wall=${wall}s peak=${mem:-?} GB"
    done
  done
  echo "=== end $(date +%F\ %T) $(uptime)"
}
if [[ $DRY_RUN == 1 ]]; then main; else main >> "$OUT/driver.log" 2>&1; fi
