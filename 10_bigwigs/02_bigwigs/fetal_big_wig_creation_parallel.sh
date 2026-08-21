#!/bin/bash

#$ -S /bin/bash
#$ -o /wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/02_bigwigs/fetal_P2_bigwigs_bedfiles_parallel.log
#$ -e /wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/02_bigwigs/fetal_P2_bigwigs_bedfiles.err
#$ -cwd
#$ -r y
#$ -j y
#$ -l mem_free=20G
#$ -l scratch=400G
#$ -l h_rt=330:00:00
#$ -pe smp 4
#$ -m bea
#$ -M srivishal@berkeley.edu

set -euo pipefail

cd "$TMPDIR"

CELLID_DIR="/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/01_cellids/june_cellids"
OUTDIR="/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/june_fetal_parallel"
MACS2="/wynton/home/loeb/srivishal/.conda/envs/macs2_env/bin/macs2"

mkdir -p "$OUTDIR/bed"
mkdir -p "$OUTDIR/macs2_bigwigs"
mkdir -p "$OUTDIR/logs"

fragments=(
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/10_17.6wk_illmn/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/2_11.1wk_dnb/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/4_11.3wk_dnb/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/5_11.2wk_illmn/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/7_17.5wk_dnb/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/9_17.1wk_illmn/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/1_10.6wk_dnb/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/3_11.6wk_dnb/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/5_11.2wk_dnb/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/6_17.1wk_illmn/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/7_17.5wk_illmn/outs/fragments.tsv.gz"
)

samples=(
  "10_17.6wk_illmn"
  "2_11.1wk_dnb"
  "4_11.3wk_dnb"
  "5_11.2wk_illmn"
  "7_17.5wk_dnb"
  "9_17.1wk_illmn"
  "1_10.6wk_dnb"
  "3_11.6wk_dnb"
  "5_11.2wk_dnb"
  "6_17.1wk_illmn"
  "7_17.5wk_illmn"
)

celltypes=(
  "DCT_fetal"
  "Endothelial_Cell_fetal"
  "Immature_DT_fetal"
  "Immune_Cell_fetal"
  "LOH_fetal"
  "NPC_fetal"
  "Podocytes_fetal"
  "PT_fetal"
  "Stromal_Cell_fetal"
  "Transitional_Cell_fetal"
  "Ureteric_Progenitor_Cells_fetal"
  "Fetal_Principal_Cells_fetal"
  "Fetal_Urothelial_Cells_fetal"
)

export PATH="$PATH:/wynton/home/loeb/srivishal/.conda/envs/macs2_env/bin"


echo "Copying and gunzipping fragment files to scratch..."
for i in "${!fragments[@]}"; do
  echo "Copying ${samples[$i]}"
  cp "${fragments[$i]}" "${samples[$i]}_fragments.tsv.gz"
  gunzip "${samples[$i]}_fragments.tsv.gz"
done

echo "Finished preparing fragments."
ls -lh

process_cell() {
  cell="$1"
  log="$OUTDIR/logs/${cell}.log"

  {
    echo "======================================="
    echo "Processing: $cell"
    echo "Started: $(date)"
    echo "TMPDIR: $TMPDIR"

    if [[ ! -s "$CELLID_DIR/${cell}" ]]; then
      echo "WARNING: Missing or empty cell ID file: $CELLID_DIR/${cell}"
      return 0
    fi

    : > "${cell}_fragments.tsv"

    for samp in "${samples[@]}"; do
      tmp_barcodes="${cell}_${samp}_barcodes.txt"

      grep "^fetal_${samp}_" "$CELLID_DIR/${cell}" \
        | sed "s/^fetal_${samp}_//" \
        > "$tmp_barcodes" || true

      echo "$cell $samp barcode count:"
      wc -l "$tmp_barcodes"

      if [[ -s "$tmp_barcodes" ]]; then
        LC_ALL=C fgrep -f "$tmp_barcodes" "${samp}_fragments.tsv" >> "${cell}_fragments.tsv" || true
      fi

      rm -f "$tmp_barcodes"
    done

    echo "$cell matched fragments:"
    wc -l "${cell}_fragments.tsv"

    if [[ ! -s "${cell}_fragments.tsv" ]]; then
      echo "WARNING: No fragments found for $cell, skipping MACS2"
      rm -f "${cell}_fragments.tsv"
      return 0
    fi

    awk '{print $1 "\t" $2 "\t" $2+1}' "${cell}_fragments.tsv" >  "${cell}.bed"
    awk '{print $1 "\t" $3 "\t" $3+1}' "${cell}_fragments.tsv" >> "${cell}.bed"

    echo "$cell BED lines:"
    wc -l "${cell}.bed"

    "$MACS2" callpeak -t "${cell}.bed" \
      -f BED -g hs --keep-dup all \
      --outdir "$OUTDIR/macs2_bigwigs" \
      -B --SPMR --shift -75 --extsize 150 \
      -q 0.05 --nomodel --nolambda \
      --name "${cell}"

    cp "${cell}.bed" "$OUTDIR/bed/"

    rm -f "${cell}_fragments.tsv" "${cell}.bed"

    echo "Done: $cell"
    echo "Finished: $(date)"
  } > "$log" 2>&1
}

export CELLID_DIR OUTDIR MACS2 TMPDIR
export -f process_cell

max_jobs="${NSLOTS:-4}"
echo "Running up to $max_jobs cell types in parallel."

running=0

for cell in "${celltypes[@]}"; do
  process_cell "$cell" &

  running=$((running + 1))

  if [[ "$running" -ge "$max_jobs" ]]; then
    wait -n
    running=$((running - 1))
  fi
done

wait

echo "All cell types complete."
ls -lh "$OUTDIR/bed"
ls -lh "$OUTDIR/macs2_bigwigs"
