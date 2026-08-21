#!/bin/bash
#$ -cwd
#$ -j y
#$ -o 200131_cortex_scATAC_2_atac_doublet_removal.log
#$ -l mem_free=30G
#$ -l h_rt=3:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript 200131_cortex_scATAC_2_atac_doublet_removal.R
