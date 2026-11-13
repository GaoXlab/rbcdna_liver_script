#!/bin/bash
set -e

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

EXP_NAME=${1:-}
if [ -z "$EXP_NAME" ]; then
    echo "Usage: $0 <exp_name>"
    exit 1
fi

message() {
    echo "[$EXP_NAME] $1"
}

cd "$PROJECT_ROOT" || exit 1
message "Start five-fold OOF feature/PC search"

PYTHONDONTWRITEBYTECODE=1 \
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 \
sbatch-conda lucky --wait -c 8 --mem 16G -q huge \
    -J "${EXP_NAME}_oof_grid" \
    -o "$FEATURE_CLASSIFICATION_DIR/${EXP_NAME}_oof_grid.%j.out" \
    -e "$FEATURE_CLASSIFICATION_DIR/${EXP_NAME}_oof_grid.%j.err" \
    python -u "$SCRIPT_DIR/evaluate_oof_grid.py" \
        --basename "$EXP_NAME" \
        --working_dir "$PROJECT_ROOT" \
        --top_features 100 200 300 400 500 600 700 800 900 1000 \
        --npcs NA 10 20 30 40 50 60

message "OOF feature/PC search finished"

