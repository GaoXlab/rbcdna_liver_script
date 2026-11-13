#!/bin/bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
EXP_NAME=${1:-hcc}
RND_NAME="${EXP_NAME}_randomized"
cd "$PROJECT_ROOT"
export PYTHONDONTWRITEBYTECODE=1

# Freeze one permutation and reuse the existing five folds without splitting IDs again.
sbatch-conda lucky --wait -c 1 --mem 2G -q huge \
    -J "${RND_NAME}_prepare" \
    -o "$PROJECT_ROOT/${RND_NAME}_prepare.%j.out" \
    -e "$PROJECT_ROOT/${RND_NAME}_prepare.%j.err" \
    python "$SCRIPT_DIR/randomized_oof.py" prepare \
        --basename "$EXP_NAME" --working_dir "$PROJECT_ROOT"

pids=()
for i in {1..5}; do
    FOLD_NAME="${RND_NAME}_trncv_$i"
    OUTPUT_PREFIX="$FOLD_NAME" WORKING_DIR="$PROJECT_ROOT/$FOLD_NAME" \
    sbatch-conda lucky --wait -c 1 --mem 2G -q huge \
        -J "${FOLD_NAME}_step2" \
        -o "$PROJECT_ROOT/$FOLD_NAME/step2.%j.out" \
        -e "$PROJECT_ROOT/$FOLD_NAME/step2.%j.err" \
        bash -e "$SCRIPT_DIR/step2.sh" "$FOLD_NAME" \
            --split-mode nested_cv_validation \
            --split-pool-ids "$MODEL_DATA_DIR/$EXP_NAME.trn.ids.txt" \
            --config-name "${EXP_NAME}_trncv_$i" &
    pids+=("$!")
done

failed=0
for pid in "${pids[@]}"; do
    if ! wait "$pid"; then failed=1; fi
done
if (( failed )); then
    echo "A randomized Step 2 job failed; model fitting was not submitted." >&2
    exit 1
fi

OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 \
sbatch-conda lucky --wait -c 8 --mem 16G -q huge \
    -J "${RND_NAME}_evaluate" \
    -o "$PROJECT_ROOT/$RND_NAME/evaluate.%j.out" \
    -e "$PROJECT_ROOT/$RND_NAME/evaluate.%j.err" \
    python -u "$SCRIPT_DIR/randomized_oof.py" evaluate \
        --basename "$EXP_NAME" --working_dir "$PROJECT_ROOT"
