#!/bin/bash
#$ -cwd
#$ -j y
#$ -o rna_integration.log
#$ -l mem_free=200G
#$ -l h_rt=7:00:00
#$ -pe smp 1e
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r
Rscript rna_integration2.R
