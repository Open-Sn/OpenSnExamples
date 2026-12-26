#!/usr/bin/env bash
# Makes the meshes of this example with the generators of scripts/ (25 files, 733 MB).
#
# usage: OPENSN_SRC=<OpenSn source tree> SWEEP_UNCOLLIDED=<clone> ./make_meshes.sh [NAME ...]
#
#   NAME              a group (square, blocks, dogleg, pne, chamber) or one mesh, with or
#                     without its extension (target_chamber_h10); without NAME, every mesh
#   HULL_MESHES       folder that receives the meshes (default: meshes/ here)
#   PYTHON            Python with numpy and the gmsh module (default: python3)
#   OPENSN_SRC        source tree of OpenSn, needed by the group dogleg: the dog-leg meshes of
#                     its test suite (test/assets/mesh/kobayashi) are refined
#   SWEEP_UNCOLLIDED  clone of github.com/ragusa/sweep_uncollided, branch reflected, commit
#                     908cb74, needed by the group pne: it stores the meshes of the earlier paper
#
# The meshes are made one after the other, each on one thread. A file that exists is kept:
# delete it to make it again. A mesh that fails does not stop the others; the script then ends
# with a non-zero status. Each new file is compared with the SHA-256 of the file the paper
# used (meshes/sha256.txt). meshes/README.md lists the command, the size and the number of
# cells of every mesh. The groups square, blocks, dogleg and pne take about a minute together;
# the seven meshes of the group chamber take much longer (meshes/README.md).
set -u
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python="${PYTHON:-python3}"
out="${HULL_MESHES:-$here/meshes}"
sums="$here/meshes/sha256.txt"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

wanted=("$@")
known=()
failed=()
mode=names

selected() {  # group file
  [ ${#wanted[@]} -eq 0 ] && return 0
  local name
  for name in "${wanted[@]}"; do
    if [ "$name" = "$1" ] || [ "$name" = "$2" ] || [ "$name" = "${2%.*}" ]; then return 0; fi
  done
  return 1
}

# mesh GROUP FILE GENERATOR [ARGUMENT ...]: the argument OUT stands for the file to write.
mesh() {
  local group="$1" file="$2" generator="$3"
  shift 3
  if [ "$mode" = names ]; then
    known+=("$group" "$file" "${file%.*}")
    return 0
  fi
  selected "$group" "$file" || return 0
  if [ -e "$out/$file" ]; then
    echo "$(date '+%F %T') $file: kept, it exists"
    return 0
  fi
  if [ "$group" = dogleg ] && [ -z "${OPENSN_SRC:-}" ]; then
    echo "$(date '+%F %T') $file: FAILED, set OPENSN_SRC to the OpenSn source tree"
    failed+=("$file")
    return 0
  fi
  if [ "$group" = pne ] && [ -z "${SWEEP_UNCOLLIDED:-}" ]; then
    echo "$(date '+%F %T') $file: FAILED, set SWEEP_UNCOLLIDED to the clone of sweep_uncollided"
    failed+=("$file")
    return 0
  fi
  # The mesh is written under another name and renamed when it is complete.
  local partial="$out/partial_$file" arguments=() argument start=$SECONDS
  for argument in "$@"; do
    if [ "$argument" = OUT ]; then arguments+=("$partial"); else arguments+=("$argument"); fi
  done
  echo "$(date '+%F %T') $file: $generator $*"
  if "$python" "$here/scripts/$generator" "${arguments[@]}" && [ -s "$partial" ]; then
    mv "$partial" "$out/$file"
    local verdict="no SHA-256 to compare with"
    if [ -f "$sums" ] && command -v sha256sum > /dev/null; then
      local paper new
      paper="$(awk -v file="$file" '$2 == file { print $1 }' "$sums")"
      new="$(sha256sum "$out/$file" | cut -d ' ' -f 1)"
      if [ "$paper" = "$new" ]; then
        verdict="same file as the paper's"
      elif [ -n "$paper" ]; then
        verdict="DIFFERS from the paper's file"
      fi
    fi
    echo "$(date '+%F %T') $file: made in $((SECONDS - start)) s, $verdict"
  else
    rm -f "$partial"
    failed+=("$file")
    echo "$(date '+%F %T') $file: FAILED after $((SECONDS - start)) s"
  fi
}

all_meshes() {
  local n b k
  # Triangles of the square [0, 1]^2, which OpenSn extrudes into prisms.
  for n in 10 20 40; do
    mesh square "square_n${n}.obj" make_square_mesh.py "$n" --out OUT
  done
  # Cube [0, 24]^3 of two materials: at random (0) or in cubes of B boxes per side.
  for b in 0 1 2 3 6 12 24; do
    mesh blocks "blocks_n24_b${b}.msh" make_cube_mesh.py 24 --side 24 --blocks "$b" --out OUT
  done
  # Uniform refinements of the dog-leg meshes of the OpenSn test suite.
  local dogleg="${OPENSN_SRC:-}/test/assets/mesh/kobayashi"
  mesh dogleg dog_leg_T1r.msh refine_mesh.py "$dogleg/kobayashi_dog_leg.msh" OUT
  mesh dogleg dog_leg_T1rr.msh refine_mesh.py "$dogleg/kobayashi_dog_leg.msh" OUT --times 2
  mesh dogleg dog_leg_T3r.msh refine_mesh.py "$dogleg/kobayashi_dog_leg_xfine.msh" OUT
  # Meshes of the earlier paper, with the hole at the source filled.
  for k in 40 20 10; do
    mesh pne "pne_cube_k${k}.msh" pne_mesh.py cube "$k" \
      --source-repo "${SWEEP_UNCOLLIDED:-}" --out OUT
  done
  for k in 20 10; do
    mesh pne "pne_dog_leg_k${k}.msh" pne_mesh.py dog_leg "$k" \
      --source-repo "${SWEEP_UNCOLLIDED:-}" --out OUT
  done
  # Target chamber, from the smallest file to the largest.
  mesh chamber target_chamber_h10.msh make_target_chamber_mesh.py 10 --out OUT
  mesh chamber target_chamber_h10p5.msh make_target_chamber_mesh.py 10 --port-size 5 --out OUT
  mesh chamber target_chamber_h7.msh make_target_chamber_mesh.py 7 --out OUT
  mesh chamber target_chamber_h10p3.msh make_target_chamber_mesh.py 10 --port-size 3 --out OUT
  mesh chamber target_chamber_h5.msh make_target_chamber_mesh.py 5 --out OUT
  mesh chamber target_chamber_h10p2.msh make_target_chamber_mesh.py 10 --port-size 2 --out OUT
  mesh chamber target_chamber_h5p2.msh make_target_chamber_mesh.py 5 --port-size 2 --out OUT
}

# First pass: the names. An argument that is neither a group nor a mesh stops the script.
all_meshes
for name in ${wanted[@]+"${wanted[@]}"}; do
  found=no
  for entry in "${known[@]}"; do
    if [ "$name" = "$entry" ]; then found=yes; fi
  done
  if [ "$found" = no ]; then
    echo "unknown group or mesh: $name (groups: square blocks dogleg pne chamber)" >&2
    exit 2
  fi
done

mkdir -p "$out"
mode=make
all_meshes
echo "$(date '+%F %T') done; failed meshes: ${failed[*]:-none}"
[ ${#failed[@]} -eq 0 ]
