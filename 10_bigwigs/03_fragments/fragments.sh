#!/bin/bash
#$ -cwd
#$ -j y
#$ -o fragments.log
#$ -l mem_free=250G
#$ -l h_vmem=220G
#$ -l scratch=50G
#$ -l h_rt=48:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript fragments.R

