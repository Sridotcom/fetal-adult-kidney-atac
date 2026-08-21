#!/bin/bash
#$ -cwd
#$ -j y
#$ -o motif_enrichment.log
#$ -l mem_free=150G
#$ -l h_vmem=150G
#$ -l scratch=75G
#$ -l h_rt=48:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript motif_enrichment.R

