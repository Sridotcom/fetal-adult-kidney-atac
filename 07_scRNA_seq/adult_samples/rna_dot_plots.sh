#!/bin/bash
#$ -cwd
#$ -j y
#$ -o sc_rna_dot_plots.log
#$ -l mem_free=200G
#$ -l h_rt=7:00:00
#$ -pe smp 1e
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.3
Rscript rna_dot_plots.R

