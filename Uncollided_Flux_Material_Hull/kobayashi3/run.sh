#!/usr/bin/env bash
# Runs the cases of Kobayashi problem 3.
#
# usage: ./run.sh [GROUP ...]      (common/run_case.sh describes the environment variables)
#
#   case_i    without scattering: SW and TH with 8 and 512 point sources, TH with the volumetric
#             source
#   case_ii   with scattering: discrete ordinates alone, and with the uncollided flux of TH
#   sources   number of point sources: case i with 8 to 512 points on three meshes
#
# SW with 512 point sources on T2r takes 7 h on 32 threads, and with 216 points 3 h. SKIP_LONG=1
# leaves these two out.
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$here/../common/run_case.sh"

declare -A mesh=([T1]="$duct_meshes/kobayashi_dog_leg.msh"
                 [T2]="$duct_meshes/kobayashi_dog_leg_fine.msh"
                 [T2r]="$duct_meshes/kobayashi_dog_leg_xfine.msh")
[ -d "$duct_meshes" ] || { echo "set OPENSN_SRC to the source tree of OpenSn" >&2; exit 1; }

points() {  # MESH METHOD N RANKS THREADS: uncollided flux of N^3 point sources
  if [ "${SKIP_LONG:-0}" = 1 ] && [ "$1$2" = T2rSW ] && [ "$3" -ge 6 ]; then return; fi
  local sources="$meshes/sources_$1_n$3.json"
  make "$sources" "$python" "$here/make_sources.py" "${mesh[$1]}" "$3" OUT
  run "$1_$2_n$3" "$4" "$5" mode=uncollided mesh_file="${mesh[$1]}" method="$2" \
    sources_file="$sources"
}
volume() {  # MESH: uncollided flux of the volumetric source
  run "$1_TH_volume" 32 1 mode=uncollided mesh_file="${mesh[$1]}" method=TH
}

if wanted case_i; then
  for n in 2 8; do
    points T2r TH_uncorrected $n 32 1
    points T2r SW $n 1 32
  done
  volume T2r
fi
if wanted case_ii; then
  points T2r TH 2 32 1
  points T2r TH 8 32 1
  volume T2r
  for quadrature in 4x8 8x16 16x32 24x96; do
    angles="n_polar=${quadrature%x*} n_azimuthal=${quadrature#*x}"
    run T2r_SN_$quadrature 32 1 mode=sn mesh_file="${mesh[T2r]}" $angles
    for source in n2 n8 volume; do
      run T2r_TH_${source}_collided_$quadrature 32 1 mode=collided mesh_file="${mesh[T2r]}" $angles \
        uncollided_file="$runs/T2r_TH_${source}_np32_nt1.h5"
    done
  done
fi
if wanted sources; then
  for m in T1 T2 T2r; do
    volume $m
    for n in 2 3 4 6 8; do
      points $m TH $n 32 1
      points $m SW $n 1 32
    done
  done
fi
exit $failed
