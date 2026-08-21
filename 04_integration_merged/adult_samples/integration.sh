#!/bin/bash
#$ -cwd
#$ -j y
#$ -o integration.log
#$ -l mem_free=200G
#$ -l h_rt=7:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript integration.R
