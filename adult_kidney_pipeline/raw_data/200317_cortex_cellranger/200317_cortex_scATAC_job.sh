#!/bin/bash
#$ -N cellranger_atac_200317_cortex
#$ -l h_rt=240:00:00
#$ -l h_vmem=200G
#$ -pe smp 10
#$ -cwd
#$ -j y
#$ -o cellranger_atac_200317_cortex.log
#$ -M srivishal@berkeley.edu
#$ -m bea

# Cell Ranger ATAC path
CELLRANGER_ATAC_DIR=/wynton/protected/group/loeb/software/cellranger-ATAC/cellranger-atac-2.1.0
CELLRANGER_ATAC_BINARY=$CELLRANGER_ATAC_DIR/bin/cellranger-atac

# Reference genome path
REFERENCE="/wynton/protected/group/loeb/software/cellranger-ATAC/references/refdata-cellranger-arc-GRCh38-2024-A"

# Sample and fastq path
SAMPLE_NAME="200317_cortex_scATAC"
FASTQ_PATH="/wynton/protected/group/loeb/srivishal/adult_kidney/200317_cortex_cellranger/200317_cortex_fastq"

# Load environment
export PATH="$CELLRANGER_ATAC_DIR/bin:$PATH"

echo "Running Cell Ranger ATAC for sample: $SAMPLE_NAME"
$CELLRANGER_ATAC_BINARY count \
    --id="${SAMPLE_NAME}_atac" \
    --fastqs="$FASTQ_PATH" \
    --sample="$SAMPLE_NAME" \
    --reference="$REFERENCE" \
    --localcores=10 \
    --localmem=200

echo "Cell Ranger ATAC completed for $SAMPLE_NAME"
