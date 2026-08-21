#!/bin/bash
#$ -cwd
#$ -j y
#$ -o rna_new_integration.log
#$ -l mem_free=50G
#$ -l h_rt=7:00:00
#$ -pe smp 2
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript rna_new_integration.R
