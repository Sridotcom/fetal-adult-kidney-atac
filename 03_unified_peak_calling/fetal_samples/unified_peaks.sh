#!/bin/bash
#$ -cwd
#$ -j y
#$ -o unified_peaks.log
#$ -l mem_free=150G
#$ -l h_rt=5:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript unified_peaks.R
