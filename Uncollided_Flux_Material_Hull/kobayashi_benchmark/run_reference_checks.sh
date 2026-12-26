#!/bin/bash
# Checks of the reference integrator kobayashi_reference.py, which does not use OpenSn.
# Points: Gauss order 8, 12, 16 per face sub-interval (convergence), against Table 4, case i, of
# NEA/NSC/DOC(2000)4. Boxes: box order 4, 6, 8 at face order 8, against the MCNP box averages of
# Hanus et al. (2019), Table 8. reference/boxes_b8.json is the file boxes_b8.json of this script.
#
#   PYTHON=<python with numpy> OUT=<folder> ./run_reference_checks.sh
#
# One thread, lowest priority. Default OUT: reference_checks beside this script.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
P=${PYTHON:-python3}
OUT=${OUT:-$HERE/reference_checks}
mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
for o in 8 12 16; do
  /usr/bin/time -f "points order $o: %e s, %M kB" nice -n 19 "$P" "$HERE/kobayashi_reference.py" points \
    --order $o --json "$OUT/points_o$o.json" > "$OUT/points_o$o.log" 2>&1
done
for b in 4 6 8; do
  /usr/bin/time -f "boxes box-order $b: %e s, %M kB" nice -n 19 "$P" "$HERE/kobayashi_reference.py" boxes \
    --box-order $b --order 8 --json "$OUT/boxes_b$b.json" > "$OUT/boxes_b$b.log" 2>&1
done
echo done
