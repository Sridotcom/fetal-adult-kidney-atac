#!/bin/bash
#$ -cwd
#$ -j y
#$ -o TSS_enrichment_plot.log
#$ -l mem_free=64G
#$ -l h_rt=6:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript TSS_enrichment_plot.R
