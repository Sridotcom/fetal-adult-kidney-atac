#!/bin/bash
#$ -cwd
#$ -j y
#$ -o motif_enrichment.log
#$ -l mem_free=350G
#$ -l h_vmem=300G
#$ -l scratch=100G
#$ -l h_rt=72:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript motif_enrichment.R


