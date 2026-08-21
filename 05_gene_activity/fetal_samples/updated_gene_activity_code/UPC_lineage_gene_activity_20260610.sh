#!/bin/bash
#$ -cwd
#$ -j y
#$ -o UPC_lineage_gene_activity_20260610.log
#$ -l mem_free=200G
#$ -l h_rt=7:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r/4.4.2
Rscript UPC_lineage_gene_activity_20260610.R
