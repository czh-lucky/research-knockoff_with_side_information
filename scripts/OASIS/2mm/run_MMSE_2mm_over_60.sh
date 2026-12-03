#!/bin/bash

####################################
## Parameters
####################################
SCRIPT="scripts/OASIS/2mm/MMSE_knockoff_2mm_over_60.R"
LOG_DIR="logs/OASIS_MMSE_2mm_over_60"

mkdir -p "$LOG_DIR"

export SCRIPT LOG_DIR
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

####################################
## Run 100 experiments in parallel
####################################
for b in {1..100}; do
    echo "$b"
done | xargs -n 1 -P 5 bash -c '
    b="$1"
    printf -v b3 "%03d" "$b"

    log="$LOG_DIR/run${b3}.log"

    echo "Starting: b=$b"

    if Rscript "$SCRIPT" "$b" > "$log" 2>&1; then
        echo "Finished: b=$b"
    else
        echo "FAILED: b=$b (see $log)"
        exit 1
    fi
' _

####################################
## Check completion
####################################
if [ $? -eq 0 ]; then
    echo "All 100 experiments completed successfully!"
else
    echo "Some experiments failed. Please check the logs."
fi
