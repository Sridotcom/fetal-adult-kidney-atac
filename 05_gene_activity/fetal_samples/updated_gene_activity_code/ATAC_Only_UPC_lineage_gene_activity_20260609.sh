#!/bin/bash
#$ -cwd
#$ -j y
#$ -o ATAC_Only_UPC_lineage_gene_activity_20260609.log
#$ -l mem_free=200G
#$ -l h_rt=7:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r/4.4.2
Rscript ATAC_Only_UPC_lineage_gene_activity_20260609.R
