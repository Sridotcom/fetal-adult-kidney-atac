#!/bin/bash
#$ -cwd
#$ -j y
#$ -o remove_duplicates.log
#$ -l mem_free=300G
#$ -l h_vmem=250G
#$ -l scratch=75G
#$ -l h_rt=48:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript 03_dedupe_summary_rows_safetynet.R
