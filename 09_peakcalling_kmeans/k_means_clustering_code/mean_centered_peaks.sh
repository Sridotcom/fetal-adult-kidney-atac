#!/bin/bash
#$ -cwd
#$ -j y
#$ -o mean_centered_peaks.log
#$ -l mem_free=300G
#$ -l h_vmem=250G
#$ -l scratch=75G
#$ -l h_rt=48:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript mean_centered_peaks.R

