# Functions of the run.sh of every problem, which sources this file.
#
#   OPENSN_SRC   source tree of OpenSn: its test suite holds four of the duct meshes
#   OPENSN       OpenSn executable (default: $OPENSN_SRC/build/python/opensn)
#   HULL_OUTPUT  folder for the meshes, the raw runs and the figures (default: this example)
#   PYTHON       Python with numpy, h5py and the gmsh module (default: python3)
#   REPEAT       number of runs of each case (default: 1); results.py averages their times
#   CORES        cores of the machine (default: 32); more processes than that use both threads
#                of a core. The binding options are those of MPICH.
#
# Meshes, runs and logs that exist are kept: delete them to make them again.
problem="$(basename "$here")"
example="$(dirname "$here")"
output="${HULL_OUTPUT:-$example}"
export HULL_OUTPUT="$output"
opensn="${OPENSN:-${OPENSN_SRC:-}/build/python/opensn}"
python="${PYTHON:-python3}"
meshes="$output/$problem/meshes"
runs="$output/$problem/runs"
duct_meshes="${OPENSN_SRC:-}/test/assets/mesh/kobayashi"
mkdir -p "$meshes" "$runs"
[ -x "$opensn" ] || { echo "set OPENSN to the OpenSn executable" >&2; exit 1; }

# make FILE COMMAND [ARGUMENT ...]: writes FILE with COMMAND unless it exists. The word OUT
# stands for the file.
make() {
  local file="$1" partial words=() word
  shift
  [ -s "$file" ] && return 0
  partial="$(dirname "$file")/partial_$(basename "$file")"
  for word in "$@"; do
    if [ "$word" = OUT ]; then words+=("$partial"); else words+=("$word"); fi
  done
  echo "$(date '+%F %T') $(basename "$file")"
  "${words[@]}" && mv "$partial" "$file" || { echo "FAILED: $*" >&2; exit 1; }
}

# run NAME RANKS THREADS [KEY=VALUE ...]: runs $problem.py with these arguments. The files of
# the run are $runs/<NAME>_np<RANKS>_nt<THREADS>*; its log ends in .log, and in .2.log, .3.log
# for the repetitions.
run() {
  local name="$1_np$2_nt$3" ranks="$2" threads="$3" log words=() pair value repeat
  shift 3
  for pair in "$@"; do
    value="${pair#*=}"
    [[ "$value" =~ ^-?[0-9.]+$ || "$value" =~ ^(True|False)$ ]] || value="\"$value\""
    words+=(--py "${pair%%=*}=$value")
  done
  local bind=(-bind-to "core:$threads")
  [ $((ranks * threads)) -gt "${CORES:-32}" ] && bind=(-bind-to "hwthread:$threads")
  for repeat in $(seq 1 "${REPEAT:-1}"); do
    log="$runs/$name.log"
    [ "$repeat" -gt 1 ] && log="$runs/$name.$repeat.log"
    grep -qs "^RunDone" "$log" && continue
    echo "$(date '+%F %T') $problem $name"
    (cd "$runs" && OPENSN_NUM_THREADS="$threads" mpiexec -n "$ranks" "${bind[@]}" "$opensn" \
      -i "$here/$problem.py" --suppress-color --py "prefix=\"$name\"" "${words[@]}" \
      > "$log" 2>&1) || true
    grep -qs "^RunDone" "$log" || { echo "FAILED, see $log" >&2; failed=1; }
  done
}

# wanted GROUP: true when GROUP is one of the arguments of run.sh, or when there is none.
failed=0
groups=("$@")
wanted() {
  local group
  [ ${#groups[@]} -eq 0 ] && return 0
  for group in "${groups[@]}"; do [ "$group" = "$1" ] && return 0; done
  return 1
}
