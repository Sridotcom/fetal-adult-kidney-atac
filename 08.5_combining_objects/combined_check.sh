#!/bin/bash
#$ -cwd
#$ -j y
#$ -o combined_check.log
#$ -l mem_free=100G
#$ -l h_rt=48:00:00
#$ -l h_vmem=120G
#$ -l scratch=50G
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript combined_check.R
