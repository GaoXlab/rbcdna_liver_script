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

# 检查各折已准备好的输入，不复制或修改配置代码
for i in {1..5}; do
    FOLD_NAME="${EXP_NAME}_trncv_$i"
    for file in \
        "$SCRIPT_DIR/configs/configs.$FOLD_NAME.py" \
        "$MODEL_DATA_DIR/sampleinfo.$FOLD_NAME.txt" \
        "$MODEL_DATA_DIR/$FOLD_NAME.p100.ids.txt"
    do
        if [ ! -s "$file" ]; then
            message "Missing input: $file"
            exit 1
        fi
    done
done

message "Phase 1: Split 5-fold IDs"

PYTHONDONTWRITEBYTECODE=1 \
sbatch-conda lucky --wait -c 1 --mem 2G -q huge \
    -J "${EXP_NAME}_split5" \
    -o "$PROJECT_ROOT/${EXP_NAME}_split5.%j.out" \
    -e "$PROJECT_ROOT/${EXP_NAME}_split5.%j.err" \
    python "$SCRIPT_DIR/split_5_fold_full_cv.py" "$EXP_NAME" \
        --model_data_dir "$MODEL_DATA_DIR"

message "Phase 2: Submit five step2 jobs"

for i in {1..5}; do
    FOLD_NAME="${EXP_NAME}_trncv_$i"
    mkdir -p "$PROJECT_ROOT/$FOLD_NAME"

    JOB_ID=$(
        OUTPUT_PREFIX="$FOLD_NAME" \
        WORKING_DIR="$PROJECT_ROOT/$FOLD_NAME" \
        PYTHONDONTWRITEBYTECODE=1 \
        sbatch-conda lucky -c 1 --mem 2G -q huge \
            -J "${FOLD_NAME}_step2" \
            -o "$PROJECT_ROOT/$FOLD_NAME/step2.%j.out" \
            -e "$PROJECT_ROOT/$FOLD_NAME/step2.%j.err" \
            bash -e "$SCRIPT_DIR/step2.sh" "$FOLD_NAME" \
                --split-mode nested_cv_validation \
                --split-pool-ids "$MODEL_DATA_DIR/$EXP_NAME.trn.ids.txt"
    )

    message "Submitted $FOLD_NAME: $JOB_ID"
done

message "Five step2 jobs submitted."
