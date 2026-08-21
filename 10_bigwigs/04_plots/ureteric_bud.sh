#!/bin/bash
#$ -S /bin/bash
#$ -o /wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs/04_plots/ureteric_bud_bdg_to_bw.log
#$ -e /wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs/04_plots/ureteric_bud_bdg_to_bw.err
#$ -cwd
#$ -r y
#$ -l mem_free=150G
#$ -l scratch=20G
#$ -l h_rt=6:00:00
#$ -pe smp 1
#$ -m bea
#$ -M srivishal@berkeley.edu

MACS2_DIR="/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs/fetal/macs2_bigwigs"
CHROM_SIZES="/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs/hg38.chrom.sizes"
export PATH="$PATH:$HOME/.conda/envs/ucsc_tools/bin"
export LD_LIBRARY_PATH="$HOME/.conda/envs/ucsc_tools/lib:$LD_LIBRARY_PATH"

cd "$MACS2_DIR"

echo "Start: $(date)"

awk 'BEGIN{OFS="\t"} FNR==NR{cs[$1]=$2;next} ($1 in cs){if($3>cs[$1])$3=cs[$1]; if($2<$3)print}' \
  "$CHROM_SIZES" Ureteric_Bud_fetal_treat_pileup.bdg \
  | sort -k1,1 -k2,2n \
  > Ureteric_Bud_fetal_treat_pileup.bdg.clipped

bedGraphToBigWig Ureteric_Bud_fetal_treat_pileup.bdg.clipped "$CHROM_SIZES" Ureteric_Bud_fetal_treat_pileup.bw

echo "Done: $(date)"
ls -lh Ureteric_Bud_fetal_treat_pileup.bw
