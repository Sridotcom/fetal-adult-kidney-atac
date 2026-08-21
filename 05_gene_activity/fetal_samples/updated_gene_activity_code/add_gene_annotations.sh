#!/bin/bash
#$ -cwd
#$ -j y
#$ -o add_gene_annotations.log
#$ -l mem_free=200G
#$ -l h_rt=7:00:00
#$ -pe smp 1e
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r
Rscript add_gene_annotations.R
