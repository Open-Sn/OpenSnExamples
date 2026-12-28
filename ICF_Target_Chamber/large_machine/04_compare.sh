#!/bin/bash
# SPDX-License-Identifier: MIT
# Compare the fine run with the OpenMC reference and make the figures.
set -euo pipefail
source "$(dirname "$0")/env.sh"
cd "$RUN_DIR"
REFERENCE=${REFERENCE:-$EXAMPLE_DIR/openmc_reference_results.json}
"$CHAMBER_PYTHON" "$EXAMPLE_DIR/compare_openmc.py" --openmc "$REFERENCE" --opensn "$PREFIX" \
    --exact "$EXAMPLE_DIR/uncollided_reference.json" | tee "$PREFIX.comparison.txt"
"$CHAMBER_PYTHON" "$EXAMPLE_DIR/make_figures.py" --openmc "$REFERENCE" \
    --opensn "$PREFIX:$MESH, $((N_POLAR * N_AZIMUTHAL)) directions" \
    --exact "$EXAMPLE_DIR/uncollided_reference.json" --out "$RUN_DIR/assets" \
    --libraries "64 groups P3:$EXAMPLE_DIR/materials_64g_p3.h5"
