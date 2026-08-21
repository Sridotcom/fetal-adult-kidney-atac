#!/bin/bash
#$ -cwd
#$ -j y
#$ -o combining_objects.log
#$ -l mem_free=350G
#$ -l h_rt=72:00:00
#$ -l h_vmem=350G
#$ -l scratch=200G
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2

Rscript combining_objects.R
