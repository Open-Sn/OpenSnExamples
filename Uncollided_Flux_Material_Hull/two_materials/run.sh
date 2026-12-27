#!/usr/bin/env bash
# Runs the cases of the cube of two materials: tracing time against the size of the hull.
#
# usage: ./run.sh [TH] [TW]      (common/run_case.sh describes the environment variables)
#
# TW, the walk from cell to cell in every cell, takes about 4 minutes per mesh.
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$here/../common/run_case.sh"

for b in 24 12 6 3 2 1 0; do  # boxes of 1 cm per side of the cubes; 0: material at random
  make "$meshes/b$b.msh" "$python" "$here/make_mesh.py" $b OUT
  if wanted TH; then run b${b}_TH 1 1 mesh_file="$meshes/b$b.msh" method=TH; fi
done
for b in 24 3 0; do
  if wanted TW; then run b${b}_TW 1 1 mesh_file="$meshes/b$b.msh" method=TW; fi
done
exit $failed
