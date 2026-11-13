cp ../../Human_model/results/2_FeatureSelection/selected_features.bed hcc_selected.bed
python ./chrom_full_stack_batch.py ./refData ./ ./hcc_selected.bed
