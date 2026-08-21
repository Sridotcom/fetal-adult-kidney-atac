#!/bin/bash
#$ -cwd
#$ -j y
#$ -o 9_17.1wk_illmn_Scl_doublet_removal_QC.log
#$ -l mem_free=30G
#$ -l h_rt=3:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript 9_17.1wk_illmn_Scl_doublet_removal_QC.R
