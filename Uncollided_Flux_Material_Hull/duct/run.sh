#!/usr/bin/env bash
# Runs the cases of the dog-leg duct with a point source.
#
# usage: ./run.sh [GROUP ...]      (common/run_case.sh describes the environment variables)
#
#   accuracy   SW and TH on seven meshes
#   timing     SW and TH on 1, 16 and 32 processes
#   walk       TW, the walk from cell to cell in every cell: up to 1 h 40 min on one process
#   scaling    TH on 1 to 64 processes and on 1 to 32 threads
#   search     TH with the two searches of the hull and four sizes of the direction table
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$here/../common/run_case.sh"

declare -A mesh=(
  [T1]="$duct_meshes/kobayashi_dog_leg.msh"        # 4,826 tetrahedra
  [T1r]="$meshes/T1r.msh"                          # T1 refined once
  [T1rr]="$meshes/T1rr.msh"                        # and twice
  [T2]="$duct_meshes/kobayashi_dog_leg_fine.msh"   # 13,909 tetrahedra
  [T2r]="$duct_meshes/kobayashi_dog_leg_xfine.msh"
  [T2rr]="$meshes/T2rr.msh"
  [P]="$duct_meshes/kobayashi_dog_leg_pmesh"       # 9,024 polyhedra
)
[ -d "$duct_meshes" ] || { echo "set OPENSN_SRC to the source tree of OpenSn" >&2; exit 1; }
make "${mesh[T1r]}" "$python" "$here/refine_mesh.py" "${mesh[T1]}" OUT
make "${mesh[T1rr]}" "$python" "$here/refine_mesh.py" "${mesh[T1r]}" OUT
make "${mesh[T2rr]}" "$python" "$here/refine_mesh.py" "${mesh[T2r]}" OUT

if wanted accuracy; then
  for m in T1 T1r T1rr T2 T2r T2rr P; do
    run ${m}_SW 1 1 mesh_file="${mesh[$m]}" method=SW lineout=True
    run ${m}_TH_uncorrected 16 1 mesh_file="${mesh[$m]}" method=TH_uncorrected lineout=True
    run ${m}_TH 16 1 mesh_file="${mesh[$m]}" method=TH
  done
fi
if wanted timing; then
  for m in T1 T2 T2r T2rr P; do
    run ${m}_SW 1 1 mesh_file="${mesh[$m]}" method=SW lineout=True
    for ranks in 1 16 32; do
      run ${m}_TH $ranks 1 mesh_file="${mesh[$m]}" method=TH
      run ${m}_TH_uncorrected $ranks 1 mesh_file="${mesh[$m]}" method=TH_uncorrected lineout=True
    done
  done
fi
if wanted walk; then
  for m in T1 T2 P T2r T2rr; do
    run ${m}_TW 1 1 mesh_file="${mesh[$m]}" method=TW
  done
fi
if wanted scaling; then
  for ranks in 1 2 4 8 16 32 64; do run T2r_TH $ranks 1 mesh_file="${mesh[T2r]}" method=TH; done
  for ranks in 1 4 16 32 64; do run T2rr_TH $ranks 1 mesh_file="${mesh[T2rr]}" method=TH; done
  for threads in 2 4 8 16 32; do run T2r_TH 1 $threads mesh_file="${mesh[T2r]}" method=TH; done
fi
if wanted search; then
  for m in T1 T1r T1rr T2 T2r T2rr P; do
    run ${m}_TH 1 1 mesh_file="${mesh[$m]}" method=TH
    run ${m}_TH_by_ray 1 1 mesh_file="${mesh[$m]}" method=TH hull_tracer_search=segment
  done
  for m in T1 T2 T2r P; do
    for bins in 64 256 512; do
      run ${m}_TH_bins$bins 1 1 mesh_file="${mesh[$m]}" method=TH hull_tracer_direction_bins=$bins
    done
  done
  # The counts of the intersection calculations. Counting takes time: these are not timed.
  run T2r_TH_counts 1 1 mesh_file="${mesh[T2r]}" method=TH hull_tracer_statistics=True
  run T2r_TH_by_ray_counts 1 1 mesh_file="${mesh[T2r]}" method=TH hull_tracer_search=segment \
    hull_tracer_statistics=True
fi
exit $failed
