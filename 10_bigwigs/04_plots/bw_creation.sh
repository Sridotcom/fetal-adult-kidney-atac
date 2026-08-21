#!/bin/bash
#$ -S /bin/bash
#$ -o /wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/04_plots/June_P3_bedgraph_to_bigwig.log
#$ -e /wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/04_plots/June_P3_bedgraph_to_bigwig.err
#$ -cwd
#$ -r y
#$ -l mem_free=150G
#$ -l scratch=20G
#$ -l h_rt=24:00:00
#$ -pe smp 1
#$ -m bea
#$ -M srivishal@berkeley.edu

MACS2_DIR="/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/june_bigwigs/macs2_bigwigs"
CHROM_SIZES="/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/hg38.chrom.sizes"
export PATH="$PATH:$HOME/.conda/envs/ucsc_tools/bin"
export LD_LIBRARY_PATH="$HOME/.conda/envs/ucsc_tools/lib:$LD_LIBRARY_PATH"

cd "$MACS2_DIR"
trap 'rm -f *.clipped' EXIT

echo "Start: $(date)"

shopt -s nullglob
BDG_FILES=(*_treat_pileup.bdg)
if [ ${#BDG_FILES[@]} -eq 0 ]; then
  echo "No .bdg files found in $MACS2_DIR"
  exit 1
fi

for BDG in "${BDG_FILES[@]}"; do
  BW="${BDG/.bdg/.bw}"
  echo "Converting: $BDG -> $BW"

  awk 'BEGIN{OFS="\t"} FNR==NR{cs[$1]=$2;next} ($1 in cs){if($3>cs[$1])$3=cs[$1]; if($2<$3)print}' \
    "$CHROM_SIZES" "$BDG" \
    | sort -k1,1 -k2,2n \
    > "${BDG}.clipped"

  bedGraphToBigWig "${BDG}.clipped" "$CHROM_SIZES" "$BW"
  echo "Done: $BW $(date)"
done

echo "Output files:"
ls -lh *.bw
echo "End: $(date)"
