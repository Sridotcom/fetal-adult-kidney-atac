#!/bin/bash
#$ -cwd
#$ -j y
#$ -o labelled_object_creation.log
#$ -l mem_free=20G
#$ -l h_rt=7:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript labelled_object_creation_final.R
