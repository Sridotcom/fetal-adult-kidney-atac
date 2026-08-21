#!/bin/bash
#$ -cwd
#$ -j y
#$ -o fragments.log
#$ -l mem_free=80G
#$ -l h_rt=24:00:00
#$ -pe smp 8

module load R
module load htslib

echo "Copying fragments to scratch"

mkdir -p $TMPDIR/fragments

cp /wynton/group/loeb/srivishal/**/fragments.tsv.gz $TMPDIR/fragments/

echo "Rebuilding tabix indexes"

cd $TMPDIR/fragments

for f in *.tsv.gz
do
  tabix -f -p bed $f
done

echo "Copying R script"

cp combine_objects.R $TMPDIR

cd $TMPDIR

echo "Running R"

Rscript combine_objects.R

echo "Copying results back"

cp combined_atac.rds /wynton/group/loeb/srivishal/
