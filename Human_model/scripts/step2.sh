#!/bin/bash

source $(dirname ${BASH_SOURCE[0]})/config.sh
PIPELINE_NAME=$1
shift
STEP2_SPLIT_ARGS=("$@")

message() {
    local message="$1"
    message_xy "[$PIPELINE_NAME] $message"
}

message "Making train.tab"

mkdir "$PIPELINE_NAME" -p

cd "$PIPELINE_NAME" || exit 1

sbatch-conda lucky --wait -c 8 --mem 16G -J step2_common -o /dev/null -e error.log python "$SCRIPT_DIR"/step2.py "$PIPELINE_NAME" "$(pwd)" "$SCRIPT_DIR" "$MODEL_DATA_DIR" "${STEP2_SPLIT_ARGS[@]}" || exit $?

sbatch-conda lucky --wait -c 4 --mem 32G -q huge -J make_tab -o /dev/null -e error.log --open-mode=append  "$SCRIPT_DIR"/make_tab_fast.sh "$MODEL_DATA_DIR"/"$PIPELINE_NAME".trn.ids.txt trim_q30_gcc_10k_cpm train.tab

sbatch-conda lucky --wait -a 1-7 -c 16 --mem 32G -q huge -J build_tab -o /dev/null -e error.log --open-mode=append  python $SCRIPT_DIR/step2_build_tab.py "$OUTPUT_PREFIX" "$WORKING_DIR" "$SCRIPT_DIR" "$MODEL_DATA_DIR" --multi 16

message "Start feature selection"
sbatch-conda lucky -a 1-50 -c 16 --wait --mem 16G -q huge bash -c "$SCRIPT_DIR/fs.sh $PIPELINE_NAME \$SLURM_ARRAY_TASK_ID"
message "Feature selection finished"

message "Merge feature scores"
sbatch-conda lucky -c 32 --mem 64G --wait -o /dev/null -e error.log --open-mode=append python $SCRIPT_DIR/merge_p80.py "$PIPELINE_NAME"
message "Merge feature scores finished"

$SCRIPT_DIR/bed_select all."$PIPELINE_NAME".bed all."$PIPELINE_NAME".bed.out 1000

cat all."$PIPELINE_NAME".bed.out | cut -f1-3 > $FEATURE_SELECTION_OUTPUT_DIR/all."$PIPELINE_NAME".bed.out
mv all."$PIPELINE_NAME".bed $FEATURE_SELECTION_OUTPUT_DIR

message "Start building new mode"
# Run the GC build chain in one allocated Slurm job.
sbatch-conda lucky --wait -c 16 --mem 32G -q huge -J build_mode \
    -o build_mode.%j.out -e build_mode.%j.err \
    bash -ec '
        module load bedtools samtools
        "$1/new_mode.sh" "$2" "all.$2.bed.out"
        "$1/build_feature_data.sh" "$3/$2.p100.ids.txt" "$2"
        python "$1/check_mode.py" "$3/$2" 1
        if [[ -L "all.$2.tab" ]]; then rm -- "all.$2.tab"; fi
        "$1/make_all_tab.sh" "$2" "all.$2.tab"
    ' _ "$SCRIPT_DIR" "$PIPELINE_NAME" "$MODEL_DATA_DIR" || exit $?

message "Cleaning up intermediates"
if [ -s all."$PIPELINE_NAME".tab ] && [ -s all."$PIPELINE_NAME".bed.out ]; then
    __before=$(du -sk . 2>/dev/null | awk "{print \$1}")
    rm -f train.tab
    rm -f train.tab.[0-9]*
    if [ "${HCC_KEEP_FS_TABS:-0}" != "1" ]; then
        find . -maxdepth 1 -type f -name "all.$PIPELINE_NAME.tab.[0-9]*" ! -name "*.out" -delete 2>/dev/null
    fi
    __after=$(du -sk . 2>/dev/null | awk "{print \$1}")
    message "cleanup done: freed $(( (__before - __after) / 1024 )) MB (keep_fs_tabs=${HCC_KEEP_FS_TABS:-0})"
else
    message "cleanup skipped: 缺少 all.$PIPELINE_NAME.tab 或 all.$PIPELINE_NAME.bed.out，保留中间文件便于排查"
fi
