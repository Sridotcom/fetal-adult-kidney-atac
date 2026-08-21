#!/bin/bash
#$ -cwd
#$ -j y
#$ -o 01_build_variant_windows.log
#$ -l mem_free=300G
#$ -l h_vmem=250G
#$ -l scratch=75G
#$ -l h_rt=48:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript 01_build_variant_windows.R
