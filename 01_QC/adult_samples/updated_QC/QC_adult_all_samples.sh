#!/bin/bash
#$ -cwd
#$ -j y
#$ -o QC_adult_all_samples.log
#$ -l mem_free=64G
#$ -l h_rt=6:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript QC_adult_all_samples.R
