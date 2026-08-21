#!/bin/bash
#$ -cwd
#$ -j y
#$ -o rebuild_tabix.log
#$ -l mem_free=8G
#$ -l h_rt=1:00:00
#$ -pe smp 2
#$ -m ea
#$ -M srivishal@berkeley.edu

source /etc/profile.d/modules.sh

module load samtools

echo "Checking tabix..."
which tabix

FRAG="/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/fragments.tsv.gz"

echo "Processing $FRAG"

rm -f ${FRAG}.tbi

tabix -p bed $FRAG

echo "Finished rebuilding index"
