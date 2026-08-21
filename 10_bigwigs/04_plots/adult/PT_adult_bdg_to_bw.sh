#!/bin/bash
#$ -S /bin/bash
#$ -o /wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs/04_plots/PT_adult_bdg_to_bw.log
#$ -e /wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs/04_plots/PT_adult_bdg_to_bw.err
#$ -cwd
#$ -r y
#$ -l mem_free=150G
#$ -l scratch=20G
#$ -l h_rt=6:00:00
#$ -pe smp 1
#$ -m bea
#$ -M srivishal@berkeley.edu

MACS2_DIR="/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs/macs2_bigwigs"
CHROM_SIZES="/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs/hg38.chrom.sizes"

export PATH="$PATH:$HOME/.conda/envs/ucsc_tools/bin"
export LD_LIBRARY_PATH="$HOME/.conda/envs/ucsc_tools/lib:$LD_LIBRARY_PATH"

cd "$MACS2_DIR"

echo "Start: $(date)"

awk 'BEGIN{OFS="\t"} FNR==NR{cs[$1]=$2;next} ($1 in cs){if($3>cs[$1])$3=cs[$1]; if($2<$3)print}' \
  "$CHROM_SIZES" PT_adult_treat_pileup.bdg \
  | sort -k1,1 -k2,2n \
  > PT_adult_treat_pileup.bdg.clipped

bedGraphToBigWig PT_adult_treat_pileup.bdg.clipped "$CHROM_SIZES" PT_adult_treat_pileup.bw

echo "Done: $(date)"
ls -lh PT_adult_treat_pileup.bw
