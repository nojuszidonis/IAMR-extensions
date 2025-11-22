#!/bin/bash

# --- Input check ---
if [ $# -lt 3 ]; then
  echo "Usage: ./runner.sh <RA> <RADIUS> <TIME_MULTIPLIER...>"
  exit 1
fi

RA=$1
RADIUS=$2
shift 2
TIME_MULTS=("$@")  # Array of time multipliers

INPUT_FILE=inputs.2d.rayleigh-benard-circular
BACKUP_FILE=inputs.2d.rayleigh-benard-circular.bak

# --- Create backup if needed ---
if [ ! -f "$BACKUP_FILE" ]; then
  cp "$INPUT_FILE" "$BACKUP_FILE"
fi

# --- Loop over each time multiplier ---
for TIME_MULT in "${TIME_MULTS[@]}"; do
  FOLDER_NAME="${RA}_r${RADIUS}_t${TIME_MULT}"
  FOLDER_NAME="${FOLDER_NAME//./_}"  # Replace dots with underscores
  #PLOT_DIR="../Results/RB_STUDY/${FOLDER_NAME}/plt512"
  PLOT_DIR="../Results/RB_STUDY/quick/plt512"

  
  rm -R ../Results/RB_STUDY/quick

  echo ">>> Running: RA=$RA  RADIUS=$RADIUS  TIME_MULT=$TIME_MULT"
  echo ">>> Plot directory: $PLOT_DIR"

  # Restore original input file
  cp "$BACKUP_FILE" "$INPUT_FILE"

  # Apply edits
  sed -i "s/^ns\.Ra *= *.*/ns.Ra = ${RA}/" "$INPUT_FILE"
  sed -i "s/^eb2\.sphere_radius *= *.*/eb2.sphere_radius = ${RADIUS}/" "$INPUT_FILE"
  sed -i "s/^nojus\.time_multiplier *= *.*/nojus.time_multiplier = ${TIME_MULT}/" "$INPUT_FILE"
  sed -i "s|^amr\.plot_file *= .*|amr.plot_file = ${PLOT_DIR}|" "$INPUT_FILE"
    # compute final time = 10 * 1.41 * TIME_MULT
  FINAL_TIME=$(awk "BEGIN { printf \"%.6f\", 10000000000000000000000000000000000000000000 * 1.41 * ${TIME_MULT} }")

  # then overwrite the final_time line in your input file:
  sed -i "s/^stop_time *= *.*/stop_time = ${FINAL_TIME}/" "$INPUT_FILE"

  # Run simulation
  mpiexec -n 4 ./amr2d.gnu.MPI.ex "$INPUT_FILE"
done
