#!/bin/bash
#$ -S /bin/bash
#$ -o /wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/04_plots/June_P3_bedgraph_to_bigwig.log
#$ -e /wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/04_plots/June_P3_bedgraph_to_bigwig.err
#$ -cwd
#$ -r y
#$ -l mem_free=25G
#$ -l scratch=50G
#$ -l h_rt=24:00:00
#$ -pe smp 8
#$ -m bea
#$ -M srivishal@berkeley.edu

set -euo pipefail

MACS2_DIR="/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/june_fetal/macs2_bigwigs"
CHROM_SIZES="/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/hg38.chrom.sizes"

export PATH="$PATH:$HOME/.conda/envs/ucsc_tools/bin"
export LD_LIBRARY_PATH="$HOME/.conda/envs/ucsc_tools/lib:${LD_LIBRARY_PATH:-}"

echo "Start: $(date)"
echo "Parallel workers: ${NSLOTS:-1}"
echo "Scratch directory: $TMPDIR"

if [ ! -d "$MACS2_DIR" ]; then
  echo "ERROR: MACS2 directory not found: $MACS2_DIR"
  exit 1
fi

if [ ! -s "$CHROM_SIZES" ]; then
  echo "ERROR: Chromosome sizes file not found or empty: $CHROM_SIZES"
  exit 1
fi

if ! command -v bedGraphToBigWig >/dev/null 2>&1; then
  echo "ERROR: bedGraphToBigWig is not available"
  exit 1
fi

cd "$MACS2_DIR"

shopt -s nullglob
BDG_FILES=(*_treat_pileup.bdg)

if [ ${#BDG_FILES[@]} -eq 0 ]; then
  echo "No *_treat_pileup.bdg files found in $MACS2_DIR"
  exit 1
fi

echo "Found ${#BDG_FILES[@]} treatment bedGraph files"

convert_one() {
  local BDG="$1"
  local BW="${BDG%.bdg}.bw"
  local CLIPPED="$TMPDIR/${BDG}.clipped"

  echo "Converting: $BDG -> $BW at $(date)"

  awk 'BEGIN{OFS="\t"}
       FNR==NR {
         cs[$1]=$2
         next
       }
       ($1 in cs) {
         if ($3 > cs[$1]) $3=cs[$1]
         if ($2 < $3) print
       }' \
    "$CHROM_SIZES" "$MACS2_DIR/$BDG" \
    | sort -T "$TMPDIR" -k1,1 -k2,2n \
    > "$CLIPPED"

  bedGraphToBigWig \
    "$CLIPPED" \
    "$CHROM_SIZES" \
    "$MACS2_DIR/$BW"

  rm -f "$CLIPPED"

  echo "Done: $BW at $(date)"
}

export -f convert_one
export MACS2_DIR CHROM_SIZES TMPDIR
export PATH LD_LIBRARY_PATH

printf '%s\0' "${BDG_FILES[@]}" |
  xargs -0 -n 1 -P "${NSLOTS:-1}" bash -c 'convert_one "$1"' _

echo "Output files:"
ls -lh "$MACS2_DIR"/*_treat_pileup.bw

echo "End: $(date)"
