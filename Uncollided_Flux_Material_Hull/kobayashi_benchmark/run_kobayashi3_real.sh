#!/bin/bash
# Kobayashi problem 3 with the source of the benchmark (cases 3i and 3ii), with kobayashi3_real.py.
#
#   OPENSN_SRC=<OpenSn source tree> OPENSN=<executable> ./run_kobayashi3_real.sh
#   DRY_RUN=1 ./run_kobayashi3_real.sh  print the commands only
#
# Restartable: a run whose result file exists is skipped.
#
# Stage 1, uncollided (case i, and the first-collision source of case ii): meshes T1, T2, T3 x
# n = 2, 3, 4, 6, 8 point sources per direction x variants SW (1 rank, NT threads), TH and
# TU (TH without the conservation correction; NP_TH ranks, 1 thread); then the cube as a
# volumetric source (TV, once per mesh) unless VOLUMETRIC=0. Stage 2, collided (case ii): every
# uncollided file with the GLC 16x32 quadrature, and the TH files of T3 (and the TU files of T3
# with n = 2 and 8) with 4x8, 8x16 and 24x96 as well, on NP_DO ranks. Results go to $HULL_RUNS/kobayashi_benchmark/<mesh>/; each run has its
# own log (with OpenSn's peak memory) and a line in runs.jsonl there.
#
# Environment: OPENSN_SRC (its commit is recorded with every run, and the meshes are those of its
# test suite), OPENSN (default $OPENSN_SRC/build/python/opensn), HULL_RUNS (default ../runs),
# PYTHON (with numpy; default python3), MESHES, NS, VARIANTS (SH, the sweep with the hull near the
# source, can be named too), NT (threads of SW, default 32), NP_TH (32), NP_DO (32),
# STAGES ("uncollided collided"; "sn": discrete ordinates alone with the cube as a volumetric
# source, cases i and ii, the four quadratures on T3 and 16x32 on T1 and T2; run only when
# asked), SKIP_SW_T3_LARGE (default 1: no SW on T3 for n >= 6, the longest runs, about 10 h
# together on 32 threads of an idle machine with OpenSn 49d968252), VTU_ALL (1: export VTU for
# every run; default all of T1 and T2, and T3 with n = 2, 4, 8).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
: "${OPENSN_SRC:?set OPENSN_SRC to the OpenSn source tree}"
EXE=${OPENSN:-$OPENSN_SRC/build/python/opensn}
MESHDIR=$OPENSN_SRC/test/assets/mesh/kobayashi
INPUT=$HERE/kobayashi3_real.py
OUT=${HULL_RUNS:-$HERE/../runs}/kobayashi_benchmark
MESHES=${MESHES:-"T1 T2 T3"}
NS=${NS:-"2 3 4 6 8"}
VARIANTS=${VARIANTS:-"SW TH TU"}
# The cube as a volumetric source (no n): T1-T3, NP_TH ranks.
VOLUMETRIC=${VOLUMETRIC:-1}
NT=${NT:-32}
NP_TH=${NP_TH:-32}
NP_DO=${NP_DO:-32}
STAGES=${STAGES:-"uncollided collided"}
SKIP_SW_T3_LARGE=${SKIP_SW_T3_LARGE:-1}
VTU_ALL=${VTU_ALL:-0}
DRY_RUN=${DRY_RUN:-0}
declare -A MESH=([T1]=kobayashi_dog_leg.msh [T2]=kobayashi_dog_leg_fine.msh
                 [T3]=kobayashi_dog_leg_xfine.msh)

if [[ $DRY_RUN != 1 && ! -x $EXE ]]; then echo "missing $EXE" >&2; exit 1; fi
P=${PYTHON:-python3}
COMMIT=$(git -C "$OPENSN_SRC" log -1 --format=%h 2>/dev/null || echo unknown)

vtu_for() {  # mesh n
  if [[ $VTU_ALL == 1 || $1 != T3 || $2 == 2 || $2 == 4 || $2 == 8 ]]; then echo 1; else echo 0; fi
}

# run NAME MESH NP NT ARGS...: one OpenSn run in $OUT/MESH, skipped when its JSON exists.
run() {
  local name=$1 mesh=$2 np=$3 nt=$4; shift 4
  local dir=$OUT/$mesh
  mkdir -p "$dir"
  local result
  if [[ $name == *_ii_* ]]; then result=$dir/${name}_case_ii.json; else result=$dir/${name}_case_i.json; fi
  local bind="-bind-to core"
  [[ $nt -gt 1 ]] && bind="-bind-to core:$nt"
  local cmd=(mpiexec -n "$np" $bind "$EXE" -i "$INPUT" --suppress-color
             --py "mesh_file=\"$MESHDIR/${MESH[$mesh]}\"" --py "prefix=\"$name\"" "$@")
  if [[ -s $result ]]; then echo "done already: $mesh/$name"; return 0; fi
  if [[ $DRY_RUN == 1 ]]; then echo "(cd $dir && OPENSN_NUM_THREADS=$nt ${cmd[*]})"; return 0; fi
  echo "$(date +%F\ %T) start $mesh/$name (np $np, nt $nt)"
  local t0=$(date +%s.%N)
  (cd "$dir" && OPENSN_NUM_THREADS=$nt "${cmd[@]}" > "$name.log" 2>&1)
  local rc=$?
  local t1=$(date +%s.%N)
  local wall=$(echo "$t1 - $t0" | bc)
  local mem=$(grep -h "Total peak host memory usage" "$dir/$name.log" | tail -1 | awk '{print $(NF-1)}')
  echo "{\"name\": \"$name\", \"mesh\": \"$mesh\", \"ranks\": $np, \"threads\": $nt, \"rc\": $rc, \"wall_seconds\": $wall, \"peak_memory_gb\": \"${mem:-}\", \"opensn_commit\": \"$COMMIT\", \"finished\": \"$(date +%FT%T)\", \"host_load\": \"$(cut -d' ' -f1-3 /proc/loadavg)\"}" >> "$OUT/runs.jsonl"
  echo "$(date +%F\ %T) end   $mesh/$name rc=$rc wall=${wall}s peak=${mem:-?} GB"
  return $rc
}

mkdir -p "$OUT/sources"
for stage in $STAGES; do
  [[ $stage == sn ]] && continue
  for mesh in $MESHES; do
    for n in $NS; do
      src=$OUT/sources/${mesh}_n$n.json
      if [[ ! -s $src ]]; then
        $P "$HERE/kobayashi_mesh.py" sources "$MESHDIR/${MESH[$mesh]}" "$n" "$src" || exit 1
      fi
      for v in $VARIANTS; do
        if [[ $v == SW && $mesh == T3 && $n -ge 6 && $SKIP_SW_T3_LARGE == 1 ]]; then continue; fi
        unc=k3r_${mesh}_n${n}_${v}
        if [[ $stage == uncollided ]]; then
          if [[ $v == TH || $v == TU ]]; then np=$NP_TH; nt=1; else np=1; nt=$NT; fi
          run "$unc" "$mesh" "$np" "$nt" --py "mode=\"uncollided\"" --py "variant=\"$v\"" \
              --py "sources_file=\"$src\"" --py "vtu=$(vtu_for "$mesh" "$n")" --py slices=1
        else
          [[ $DRY_RUN == 1 || -s $OUT/$mesh/$unc.h5 ]] || { echo "no $mesh/$unc.h5: skip its collided runs"; continue; }
          quads="16x32"
          [[ $v == TH && $mesh == T3 ]] && quads="4x8 8x16 16x32 24x96"
          # TH without the correction: the four quadratures for 8 and 512 point sources on T3.
          [[ $v == TU && $mesh == T3 && ( $n == 2 || $n == 8 ) ]] && quads="4x8 8x16 16x32 24x96"
          for q in $quads; do
            slices=0; [[ $v == TH || $v == TU ]] && slices=1
            run "${unc}_ii_$q" "$mesh" "$NP_DO" 1 --py "mode=\"collided\"" \
                --py "uncollided_file=\"$unc.h5\"" --py "n_polar=${q%x*}" \
                --py "n_azimuthal=${q#*x}" --py "slices=$slices" --py "vtu=$(vtu_for "$mesh" "$n")"
          done
        fi
      done
    done
  done
done
# The volumetric source, once per mesh, after the point-source runs of the same stage.
if [[ $VOLUMETRIC == 1 ]]; then
  for stage in $STAGES; do
    [[ $stage == sn ]] && continue
    for mesh in $MESHES; do
      unc=k3r_${mesh}_TV
      if [[ $stage == uncollided ]]; then
        run "$unc" "$mesh" "$NP_TH" 1 --py "mode=\"uncollided\"" --py "variant=\"TV\"" \
            --py "vtu=1" --py slices=1
      else
        [[ $DRY_RUN == 1 || -s $OUT/$mesh/$unc.h5 ]] || { echo "no $mesh/$unc.h5: skip its collided runs"; continue; }
        quads="16x32"; [[ $mesh == T3 ]] && quads="4x8 8x16 16x32 24x96"
        for q in $quads; do
          run "${unc}_ii_$q" "$mesh" "$NP_DO" 1 --py "mode=\"collided\"" \
              --py "uncollided_file=\"$unc.h5\"" --py "n_polar=${q%x*}" \
              --py "n_azimuthal=${q#*x}" --py "slices=1" --py "vtu=1"
        done
      fi
    done
  done
fi
# Discrete ordinates alone (no uncollided flux): only when STAGES names "sn".
if [[ " $STAGES " == *" sn "* ]]; then
  for mesh in $MESHES; do
    quads="16x32"; [[ $mesh == T3 ]] && quads="4x8 8x16 16x32 24x96"
    for q in $quads; do
      for c in ii i; do
        run "k3r_${mesh}_DO_${c}_$q" "$mesh" "$NP_DO" 1 --py "mode=\"sn\"" --py "case=\"$c\"" \
            --py "n_polar=${q%x*}" --py "n_azimuthal=${q#*x}" --py "slices=1" --py "vtu=1"
      done
    done
  done
fi
echo "all done $(date +%F\ %T)"
