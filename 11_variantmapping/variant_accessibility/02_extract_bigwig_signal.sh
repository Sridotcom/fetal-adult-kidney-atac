#!/bin/bash
#$ -cwd
#$ -j y
#$ -o 02_extract_bigwig_signal.log
#$ -l mem_free=100G
#$ -l h_vmem=150G
#$ -l scratch=75G
#$ -l h_rt=12:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript 02_extract_bigwig_signal.R
