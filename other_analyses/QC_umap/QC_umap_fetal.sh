#!/bin/bash
#$ -cwd
#$ -j y
#$ -o QC_umap_fetal..log
#$ -l mem_free=200G
#$ -l h_rt=7:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript QC_umap_fetal.R

