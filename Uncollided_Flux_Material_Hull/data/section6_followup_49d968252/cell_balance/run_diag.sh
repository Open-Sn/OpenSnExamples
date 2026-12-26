#!/bin/bash
# Untimed diagnostic runs (2026-12-19, repeated 2026-12-20 with the file of the cells):
# uncorrected cell balance, read before the conservation correction scales anything.
# Executable: ~/repo/opensn-hull-diag (49d968252 + log-only lines + the optional file).
source /etc/profile.d/modules.sh; module purge; module load opensn/oneapi/2026.2.0
export OPENSN_NUM_THREADS=1
EXE=$HOME/repo/opensn-hull-diag/build-oneapi/python/opensn
IN=$HOME/repo/hull-upstream-gates/paper_inputs
OPENSN_DIAG_RESIDUAL_FILE=diag_dogleg_T3_C_np1_residual.bin mpiexec -n 1 -bind-to core $EXE -i $IN/kobayashi_dog_leg.py --suppress-color --py mesh_file=\"$HOME/repo/opensn-hull-final-campaign/test/assets/mesh/kobayashi/kobayashi_dog_leg_xfine.msh\" --py strategy=\"C\" --py prefix=\"diag_dogleg_T3_C_np1\" > diag_dogleg_T3_C_np1.log 2>&1; echo rc $?
OPENSN_DIAG_RESIDUAL_FILE=diag_chamber_h5p2_C_np16_residual.bin mpiexec -n 16 -bind-to core $EXE -i $IN/target_chamber.py --suppress-color --py strategy=\"C\" --py mesh_file=\"$HOME/repo/opensn-hull-paper/meshes/target_chamber_h5p2.msh\" --py prefix=\"diag_chamber_h5p2_C_np16\" > diag_chamber_h5p2_C_np16.log 2>&1; echo rc $?
