#!/bin/bash
#$ -cwd
#$ -j y
#$ -o fetal_dot_plot.log
#$ -l mem_free=20G
#$ -l h_rt=7:00:00
#$ -pe smp 1
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI
module load r/4.4.2
Rscript fetal_dot_plot.R
