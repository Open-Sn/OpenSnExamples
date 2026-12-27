#!/usr/bin/env bash
# Runs the cases of the homogeneous cube: accuracy on tetrahedra, hexahedra and prisms.
#
# usage: ./run.sh      (common/run_case.sh describes the environment variables)
#
# SWEEP_UNCOLLIDED is a clone of github.com/ragusa/sweep_uncollided, branch reflected. Without
# it, the tetrahedral meshes of the earlier paper cannot be made and their cases are skipped.
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$here/../common/run_case.sh"

if [ -n "${SWEEP_UNCOLLIDED:-}" ]; then
  for k in 40 20 10; do
    make "$meshes/k$k.msh" "$python" "$here/complete_cube_mesh.py" "$SWEEP_UNCOLLIDED" $k OUT
    for method in SW TH_uncorrected TH; do
      run tetrahedra_${k}_$method 1 1 cells=tetrahedra mesh_file="$meshes/k$k.msh" method=$method
    done
  done
fi
for n in 10 20 40 80; do
  for method in SW TH; do
    run hexahedra_${n}_$method 1 1 cells=hexahedra n=$n method=$method
  done
done
for n in 10 20 40; do
  make "$meshes/square_$n.obj" "$python" "$here/make_square_mesh.py" $n OUT
  for method in SW TH; do
    run prisms_${n}_$method 1 1 cells=prisms mesh_file="$meshes/square_$n.obj" n=$n method=$method
  done
done
exit $failed
