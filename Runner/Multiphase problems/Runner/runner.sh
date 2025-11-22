#!/bin/bash

# Usage:
#   ./runner.sh inputs.2d.lid-driven 16 32 64

# --------- FUNCTIONS ---------

check_arguments() {
    if [ $# -lt 2 ]; then
        echo "Usage: $0 <inputs_file> <n_cell_value1> [n_cell_value2] [n_cell_value3] ..."
        exit 1
    fi
}

setup_environment() {
    INPUTS_FILE="$1"
    shift
    NCELL_VALUES=("$@")

    # Extract base name (strip "inputs.2d." from file name)
    BASE_NAME=$(basename "$INPUTS_FILE")
    BASE_NAME="${BASE_NAME#inputs.2d.}"

    RESULTS_DIR="../Results/${BASE_NAME}"
    mkdir -p "$RESULTS_DIR"
}

update_inputs_file() {
    local ncell="$1"
    sed -i "s/^amr\.n_cell = .*/amr.n_cell = ${ncell} ${ncell}/" "$INPUTS_FILE"
    sed -i "s|^amr\.plot_file = .*|amr.plot_file = ${RESULTS_DIR}/plt${ncell}|" "$INPUTS_FILE"
    echo "Updated amr.n_cell = ${ncell} ${ncell} and amr.plot_file = ${RESULTS_DIR}/plt${ncell} in $INPUTS_FILE."
}

clean_previous_outputs() {
    local ncell="$1"
    rm -rf "${RESULTS_DIR}/plt${ncell}"*
}

run_simulation() {
    echo "Running ./amr2d.gnu.MPI.ex $INPUTS_FILE ..."
    mpiexec -n 4 ./amr2d.gnu.MPI.ex "$INPUTS_FILE"
}

handle_plot_directory() {
    local ncell="$1"
    local generated_dir
    generated_dir=$(find "${RESULTS_DIR}/" -maxdepth 1 -type d -name "plt${ncell}*" | head -n 1)

    if [ -n "$generated_dir" ]; then
        echo "Renaming $generated_dir to ${RESULTS_DIR}/plt${ncell}"
        rm -rf "${RESULTS_DIR}/plt${ncell}"
        mv "$generated_dir" "${RESULTS_DIR}/plt${ncell}"
    else
        echo "Warning: no plotfile directory found for plt${ncell}"
    fi
}



generate_ascii_outputs() {
    local ncell="$1"
    echo "Writing ASCII outputs for $ncell into ${RESULTS_DIR}/plt${ncell}/..."

    ./WritePlotfileToASCII2d.gnu.DEBUG.ex infile=${RESULTS_DIR}/plt${ncell} full > ${RESULTS_DIR}/plt${ncell}/full${ncell}.txt

    local slice_low=$((ncell / 2 - 1))
    local slice_high=$((ncell / 2))

    ./WritePlotfileToASCII2d.gnu.DEBUG.ex infile=${RESULTS_DIR}/plt${ncell} vertical ${slice_low} > ${RESULTS_DIR}/plt${ncell}/vertical_low${ncell}.txt
    ./WritePlotfileToASCII2d.gnu.DEBUG.ex infile=${RESULTS_DIR}/plt${ncell} vertical ${slice_high} > ${RESULTS_DIR}/plt${ncell}/vertical_high${ncell}.txt

    ./WritePlotfileToASCII2d.gnu.DEBUG.ex infile=${RESULTS_DIR}/plt${ncell} horizontal ${slice_low} > ${RESULTS_DIR}/plt${ncell}/horizontal_low${ncell}.txt
    ./WritePlotfileToASCII2d.gnu.DEBUG.ex infile=${RESULTS_DIR}/plt${ncell} horizontal ${slice_high} > ${RESULTS_DIR}/plt${ncell}/horizontal_high${ncell}.txt
}


average_slices() {
    local ncell="$1"

    echo "Averaging vertical slices for $ncell..."
    head -n 5 "${RESULTS_DIR}/plt${ncell}/vertical_low${ncell}.txt" > "${RESULTS_DIR}/plt${ncell}/vertical${ncell}.txt"
    paste "${RESULTS_DIR}/plt${ncell}/vertical_low${ncell}.txt" "${RESULTS_DIR}/plt${ncell}/vertical_high${ncell}.txt" | \
    tail -n +6 | awk '{
        half = NF/2
        printf "%f %f %f ", ($1 + $(half+1))/2, ($2 + $(half+2))/2, ($3 + $(half+3))/2;
        for (i=4; i<=half; i++) {
            printf "%f ", ($i + $(i+half))/2;
        }
        printf "\n";
    }' >> "${RESULTS_DIR}/plt${ncell}/vertical${ncell}.txt"

    echo "Averaging horizontal slices for $ncell..."
    head -n 5 "${RESULTS_DIR}/plt${ncell}/horizontal_low${ncell}.txt" > "${RESULTS_DIR}/plt${ncell}/horizontal${ncell}.txt"
    paste "${RESULTS_DIR}/plt${ncell}/horizontal_low${ncell}.txt" "${RESULTS_DIR}/plt${ncell}/horizontal_high${ncell}.txt" | \
    tail -n +6 | awk '{
        half = NF/2
        printf "%f %f %f ", ($1 + $(half+1))/2, ($2 + $(half+2))/2, ($3 + $(half+3))/2;
        for (i=4; i<=half; i++) {
            printf "%f ", ($i + $(i+half))/2;
        }
        printf "\n";
    }' >> "${RESULTS_DIR}/plt${ncell}/horizontal${ncell}.txt"
}

cleanup_temp_files() {
    local ncell="$1"
    rm -f "${RESULTS_DIR}/plt${ncell}/vertical_low${ncell}.txt" "${RESULTS_DIR}/plt${ncell}/vertical_high${ncell}.txt"
    rm -f "${RESULTS_DIR}/plt${ncell}/horizontal_low${ncell}.txt" "${RESULTS_DIR}/plt${ncell}/horizontal_high${ncell}.txt"
}

# --------- MAIN FUNCTION ---------

main() {
    check_arguments "$@"
    setup_environment "$@"

    for ncell in "${NCELL_VALUES[@]}"; do
        update_inputs_file "$ncell"
        clean_previous_outputs "$ncell"
        run_simulation
        handle_plot_directory "$ncell"
        generate_ascii_outputs "$ncell"
        average_slices "$ncell"
        cleanup_temp_files "$ncell"
    done
}

# --------- RUN ---------

main "$@"
