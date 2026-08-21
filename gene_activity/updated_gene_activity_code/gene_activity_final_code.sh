#!/bin/bash
#$ -cwd
#$ -j y
#$ -o gene_activity_final_code.log
#$ -l mem_free=200G
#$ -l h_rt=7:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript gene_activity_final_code.R
