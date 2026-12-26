#!/bin/bash
# VisIt pictures of the real Kobayashi problem 3 runs (kobayashi_visit_figures.py), headless.
#
#   ./visit_figures_real.sh                      production set: T3; case i SW vs TH with n = 4
#                                                (no SW run on T3 for n >= 6 by default), TH n = 8;
#                                                case ii TH, n = 8, 24x96
#   MESH=T1 N=2 N_I=2 QUAD=16x32 OUT=<folder> ./visit_figures_real.sh
# Reads the runs of run_kobayashi3_real.sh in RUNS (default $HULL_RUNS/kobayashi_benchmark, or
# ../runs/kobayashi_benchmark); writes to OUT (default ../figures/kobayashi_visit). Needs VisIt
# (3.5.0 was used): the command visit, or the module visit/3.5.0.
#
# Pictures (all on the same log colour scale [VMIN, VMAX], so that they compare side by side):
#   k3r_<mesh>_n<N_I>_<SW|TH>_i_{z5,z35,x35,cutaway}.png case i (uncollided = total), SW and TH
#   k3r_<mesh>_n<n>_TH_i_*.png                           case i, TH, n = N
#   k3r_<mesh>_n<n>_TH_ii_<quad>_total_*.png             case ii total flux
#   k3r_<mesh>_n<n>_TH_ii_<quad>_collided_*.png          case ii collided flux (total - uncollided,
#                                                        node by node, from the same file)
#   k3r_<mesh>_TV_i_*.png, k3r_<mesh>_TV_ii_<quad>_{total,collided}_*.png
#                                                        the same with the volumetric source (run
#                                                        key TV: "TH, volumetric source" in the paper)
# VisIt processes at nice 19, one per core from CORE (default 20) on. PARALLEL=1 runs them all at
# once (for a pause of the timing campaign); by default one after the other on CORE.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
RUNS=${RUNS:-${HULL_RUNS:-$HERE/../runs}/kobayashi_benchmark}
MESH=${MESH:-T3}
N=${N:-8}
N_I=${N_I:-4}
QUAD=${QUAD:-24x96}
OUT=${OUT:-$HERE/../figures/kobayashi_visit}
VMIN=${VMIN:-1e-6}
VMAX=${VMAX:-1e1}
CORE=${CORE:-20}
PARALLEL=${PARALLEL:-0}
VARIANTS=${VARIANTS:-"SW TH"}
command -v visit > /dev/null || { source /etc/profile.d/modules.sh; module load visit/3.5.0; }
mkdir -p "$OUT"
# VisIt writes its session log (visitlog.py) into the working directory: run it in a scratch one.
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
NEXT=$CORE
vis() {
  if [[ $PARALLEL == 1 ]]; then
    local w; w=$(mktemp -d -p "$WORK")
    (cd "$w" && nice -n 19 taskset -c "$NEXT" visit -nowin -cli \
       -s "$HERE/kobayashi_visit_figures.py" --out "$OUT" --min "$VMIN" --max "$VMAX" "$@") &
    NEXT=$((NEXT + 1))
  else
    (cd "$WORK" && nice -n 19 taskset -c "$CORE" visit -nowin -cli \
       -s "$HERE/kobayashi_visit_figures.py" --out "$OUT" --min "$VMIN" --max "$VMAX" "$@")
  fi
}
RUNS=$(cd "$RUNS" && pwd)
OUT=$(cd "$OUT" && pwd)
D=$RUNS/$MESH
for v in $VARIANTS; do
  f=$D/k3r_${MESH}_n${N_I}_${v}_uncollided.pvtu
  if [[ -s $f ]]; then vis --pvtu "$f" --name "k3r_${MESH}_n${N_I}_${v}_i"; else echo "missing $f"; fi
done
f=$D/k3r_${MESH}_n${N}_TH_uncollided.pvtu
if [[ $N != "$N_I" && -s $f ]]; then vis --pvtu "$f" --name "k3r_${MESH}_n${N}_TH_i"; fi
t=$D/k3r_${MESH}_n${N}_TH_ii_${QUAD}_total.pvtu
if [[ -s $t ]]; then
  vis --pvtu "$t" --name "k3r_${MESH}_n${N}_TH_ii_${QUAD}_total"
  vis --pvtu "$t" --collided --name "k3r_${MESH}_n${N}_TH_ii_${QUAD}_collided"
else
  echo "missing $t"
fi
f=$D/k3r_${MESH}_TV_uncollided.pvtu
if [[ -s $f ]]; then vis --pvtu "$f" --name "k3r_${MESH}_TV_i"; else echo "missing $f"; fi
t=$D/k3r_${MESH}_TV_ii_${QUAD}_total.pvtu
if [[ -s $t ]]; then
  vis --pvtu "$t" --name "k3r_${MESH}_TV_ii_${QUAD}_total"
  vis --pvtu "$t" --collided --name "k3r_${MESH}_TV_ii_${QUAD}_collided"
else
  echo "missing $t"
fi
wait
