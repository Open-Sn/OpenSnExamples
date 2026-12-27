#!/usr/bin/env bash
# Runs the cases of the target chamber.
#
# usage: ./run.sh [GROUP ...]      (common/run_case.sh describes the environment variables)
#
#   accuracy   SW and TH on seven meshes
#   timing     SW and TH on 1, 16 and 32 processes
#   walk       TW, the walk from cell to cell in every cell: 13 h on one process
#   scaling    TH on 1 to 64 processes
#   search     TH with counts of the intersection calculations
#
# A mesh H_P has cells of H cm in the wall and the shield and of P cm along the edges of the
# beams; it is written H(P) in the manuscript.
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$here/../common/run_case.sh"

chamber() {  # MESH CASE RANKS [KEY=VALUE ...]
  local mesh="$1" name="$2" ranks="$3"
  shift 3
  make "$meshes/$mesh.msh" "$python" "$here/make_mesh.py" "$mesh" OUT
  run "${mesh}_$name" "$ranks" 1 mesh_file="$meshes/$mesh.msh" "$@"
}

if wanted accuracy; then
  for m in 10 7 5 10_5 10_3 10_2 5_2; do
    chamber $m SW 1 method=SW
    chamber $m TH_uncorrected 16 method=TH_uncorrected
    chamber $m TH 16 method=TH
  done
fi
if wanted timing; then
  for m in 10 7 5 10_2 5_2; do
    chamber $m SW 1 method=SW
    for ranks in 1 16 32; do
      chamber $m TH_uncorrected $ranks method=TH_uncorrected
      chamber $m TH $ranks method=TH
    done
  done
fi
if wanted walk; then
  for m in 10 7 5 10_2; do chamber $m TW 1 method=TW; done
fi
if wanted scaling; then
  for ranks in 1 4 16 32 64; do chamber 7 TH $ranks method=TH; done
fi
if wanted search; then
  for m in 10 5 10_2; do
    chamber $m TH_counts 16 method=TH hull_tracer_statistics=True
  done
  chamber 10 TH_bins1024_counts 16 method=TH hull_tracer_direction_bins=1024 \
    hull_tracer_statistics=True
fi
exit $failed
