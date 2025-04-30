# rbcdna_liver_script

This project provides a bioinformatics pipeline for preprocessing rbcDNA whole-genome sequencing data. The preprocessing pipeline is implemented in shell scripts.

## 1. Directory structure

```text
├── 01.pipeline_preprocess.sh
├── 02.batch_build_gcc_files.sh
└── correctGCBias
```

## 2. Preprocessing the rbcDNA WGS data
The analysis pipeline for preprocessing the rbcDNA whole-genome sequencing data is `01.pipeline_preprocess.sh`.  
The pipeline reads the location of the FastQ files and the output directory from environment variables, as well as the type of genome. When using the pipeline, ensure that the specified locations contain the `sample_name_1.fq.gz` and `sample_name_2.fq.gz` files.
```bash
export SAMPLE_NAME=$SAMPLE_NAME;export SOURCE=$SOURCE_DIR;export OUTPUT_DIR=$OUTPUT_DIR;export GENOME_TYPE=$GENOME_TYPE;./01.pipeline_preprocess.sh
```

For human whole-genome sequencing rbcDNA samples, you need to run an additional preprocessing step using the 02.batch_build_gcc_files.sh script to generate GC-content calibration files. 

```bash
# $TARGET_DIR should be set to Human/04.mndna_model/modelData/bam
./02.batch_build_gcc_files.sh $OUTPUT_DIR $TARGET_DIR
```
## Software version and hardware requirements

- bwa-mem2@2.2.1
- samtools@1.10
- bedtools@2.27.1
- php@7.4
- deeptools@3.3.2
- Python@3.8
- R@4.2.2+
