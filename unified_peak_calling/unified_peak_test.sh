#!/bin/bash
#$ -cwd
#$ -j y
#$ -o unified_peak_test.log
#$ -l mem_free=150G
#$ -l h_rt=3:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript unified_peak_test.R
