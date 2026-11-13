# Reproduce the HCC paper's human-model results

# 1. directory structure
```text
├── bams
│   ├── gc_corrected
│   └── pipeline_trimmomatic
├── modelData
│   ├── empty
│   │   └── sorted.tab.index
│   ├── trim_q30_gcc_10k_cpm
│   │   ├── cleaned
│   │   ├── origin
│   │   └── sorted.tab.index
│   ├── hcc.*.ids.txt
│   ├── sampleinfo.hcc*.txt
│   └── ...
├── results
│   ├── 2_FeatureSelection
│   ├── 3_FeatureReduction
│   └── 4_Classification
└── scripts
```
Place the GC-corrected BAM files and their indexes in `bams/gc_corrected`. Use the renamed `Sample` IDs for BAM filenames, cohort lists and the first column of the tab-separated sample information files. The cohort lists contain one `Sample` per line and have no header. Preserve the order of `modelData/hcc.p100.ids.txt` to reproduce the 220-sample Discovery and 95-sample Test split.

# 2. run the pipeline
```bash
# Run from Human_model on the Slurm cluster
conda activate lucky
module load bedtools samtools

# Build missing 10 kb CPM columns for the Discovery cohort
MODE=trim_q30_gcc_10k_cpm
mkdir -p "modelData/$MODE/origin" "modelData/$MODE/cleaned"
while IFS= read -r sample; do
    if [ ! -s "modelData/$MODE/cleaned/$sample.raw" ]; then
        bash ./scripts/tab.cpm.sh "$MODE" "$sample"
    fi
done < modelData/hcc.trn.ids.txt

# hcc pipeline

# 1. Nested cross-validation evaluation
./scripts/run_oof_step2.sh hcc
# Wait for all five Step 2 jobs to complete successfully before running the search.
./scripts/run_oof_grid.sh hcc

# 2. Feature selection from whole-genome features
OUTPUT_PREFIX=hcc WORKING_DIR="$PWD/hcc" bash -e ./scripts/step2.sh hcc --split-mode normal

# 3. Feature reduction and model training
python ./scripts/step3.py hcc "$PWD"

# 4. For the independent test set
TYPE=hcc
## Build feature data for the 72-sample independent external test set
./scripts/build_feature_data.sh "modelData/$TYPE.indp.ids.txt" "$TYPE"
## Merge the available feature data into the final tab file
./scripts/make_all_tab.sh "$TYPE" "$TYPE/all.$TYPE.tab"
python ./scripts/step3_test.py "$TYPE" "$PWD" indp \
    --sample-info "modelData/sampleinfo.$TYPE.indp.txt"
```

The five folds use the Discovery cohort. The out-of-fold (OOF) search evaluates 100 to 1,000 ranked regions in increments of 100, with PC settings `NA`, 10, 20, 30, 40, 50 and 60. `NA` uses the original features. Step 3 expects the top-ranked setting to be a PCA–LASSO LR + XGBoost model. It fits the model on Discovery, estimates cutoffs from the OOF scores, and predicts the Test cohort. The independent prediction uses the saved model and cutoffs.

The 10 kb CPM mode requires the existing hg38 window index in `modelData/trim_q30_gcc_10k_cpm/sorted.tab.index`. Run the coverage and model-training commands on a compute node. The Step 2 and OOF wrappers require `sbatch-conda` and the Slurm `huge` QoS.

The ranked BED files are written to `results/2_FeatureSelection`. The OOF search tables, saved model, cutoffs, predictions and reports are written to `results/4_Classification`.

# 3. Prediction for additional cancer types
```bash
TYPE=hcc
## Build feature data for the 224 OtherCA samples
./scripts/build_feature_data.sh "modelData/$TYPE.otherca.ids.txt" "$TYPE"
./scripts/make_all_tab.sh "$TYPE" "$TYPE/all.$TYPE.tab"
python ./scripts/step3_test.py "$TYPE" "$PWD" otherca \
    --sample-info "modelData/sampleinfo.$TYPE.otherca.txt"
```

# 4. 