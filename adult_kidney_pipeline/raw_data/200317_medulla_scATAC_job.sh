#!/bin/bash
#$ -N cellranger_atac_200317_medulla_scATAC
#$ -l h_rt=240:00:00
#$ -l h_vmem=200G
#$ -pe smp 10
#$ -cwd
#$ -j y
#$ -o cellranger_atac_200317_medulla_scATAC.log
#$ -M srivishal@berkeley.edu
#$ -m bea

# Load Cell Ranger ATAC
CELLRANGER_ATAC_DIR=/wynton/protected/group/loeb/software/cellranger-ATAC/cellranger-atac-2.1.0
CELLRANGER_ATAC_BINARY=$CELLRANGER_ATAC_DIR/bin/cellranger-atac
export PATH="$CELLRANGER_ATAC_DIR/bin:$PATH"

# Define inputs
FASTQ_DIR="/wynton/protected/group/loeb/loeblab_adult_kidney_scATAC_fastq/200317_scATAC"
REFERENCE="/wynton/protected/group/loeb/software/cellranger-ATAC/references/refdata-cellranger-arc-GRCh38-2024-A"

echo "Running Cell Ranger ATAC for 200317_medulla_scATAC"
$CELLRANGER_ATAC_BINARY count \
  --id=200317_medulla_scATAC_atac \
  --fastqs=$FASTQ_DIR \
  --sample=200317_medulla_scATAC \
  --reference=$REFERENCE \
  --localcores=10 \
  --localmem=200

echo "200317_medulla_scATAC complete."
