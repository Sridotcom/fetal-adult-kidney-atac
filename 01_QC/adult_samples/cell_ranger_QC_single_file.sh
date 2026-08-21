#!/bin/bash
#$ -cwd
#$ -j y
#$ -o cell_ranger_QC_single_file.log
#$ -l mem_free=64G
#$ -l h_rt=6:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript cell_ranger_QC_single_file.R
