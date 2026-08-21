#!/bin/bash

#$ -S /bin/bash
#$ -o /wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/02_bigwigs/P2_bigwigs_bedfiles.log
#$ -e /wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/02_bigwigs/P2_bigwigs_bedfiles.err
#$ -cwd
#$ -r y
#$ -j y
#$ -l mem_free=20G
#$ -l scratch=400G
#$ -l h_rt=330:00:00
#$ -pe smp 1
#$ -m bea
#$ -M srivishal@berkeley.edu

cd "$TMPDIR"

CELLID_DIR="/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/01_cellids/june_cellids"
OUTDIR="/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/10_bigwigs"
MACS2="/wynton/home/loeb/srivishal/.conda/envs/macs2_env/bin/macs2"

mkdir -p "$OUTDIR/bed"
mkdir -p "$OUTDIR/macs2_bigwigs"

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
  "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200131_cortex_scATAC_2_atac/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200317_cortex_scATAC_atac/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200317_medulla_scATAC_atac/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/fragments.tsv.gz"
  "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_medulla_scATAC_atac/outs/fragments.tsv.gz"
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
  "200131_cortex_scATAC_2_atac"
  "200317_cortex_scATAC_atac"
  "200317_medulla_scATAC_atac"
  "200707_cortex_scATAC_atac"
  "200707_medulla_scATAC_atac"
)


celltypes=(
  "NPC_fetal"
  "Transitional_Cell_fetal"

  "Podocytes_fetal"
  "Podocytes_adult"
  "PEC_adult"

  "PT_fetal"
  "PT_adult"

  "LOH_fetal"
  "Descending_Limb_adult"
  "Ascending_Limb_adult"

  "Immature_DT_fetal"
  "DCT_fetal"
  "DTL_adult"

  "Ureteric_Progenitor_Cells_fetal"
  "Fetal_Principal_Cells_fetal"
  "Fetal_Urothelial_Cells_fetal"
  "Intercalated_Cell_adult"

  "Stromal_Cell_fetal"
  "Stromal_Cell_adult"

  "Endothelial_Cell_fetal"
  "Endothelial_Cell_adult"

  "Immune_Cell_fetal"
  "Myeloid_Cells_adult"
  "Lymphocytes_adult"
)

export PATH="$PATH:/wynton/home/loeb/srivishal/.conda/envs/macs2_env/bin"

# Copy and gunzip all fragment files to scratch
for i in "${!fragments[@]}"
do
  cp "${fragments[$i]}" "${samples[$i]}_fragments.tsv.gz"
  gunzip "${samples[$i]}_fragments.tsv.gz"
done
ls

# Main loop
for cell in "${celltypes[@]}"
do
  echo "Processing: $cell"

  # Grep barcodes from all sample fragment files
  for samp in "${samples[@]}"
  do
    LC_ALL=C fgrep -f "$CELLID_DIR/${cell}" "${samp}_fragments.tsv" >> "${cell}_fragments.tsv"
  done

  # Convert to BED
  awk '{print $1 "\t" $2 "\t" $2+1}' "${cell}_fragments.tsv" >  "${cell}.bed"
  awk '{print $1 "\t" $3 "\t" $3+1}' "${cell}_fragments.tsv" >> "${cell}.bed"

  # Run MACS2
  "$MACS2" callpeak -t "${cell}.bed" \
    -f BED -g hs --keep-dup all \
    --outdir "$OUTDIR/macs2_bigwigs" \
    -B --SPMR --shift -75 --extsize 150 \
    -q 0.05 --nomodel --nolambda \
    --name "${cell}"

  cp "${cell}.bed" "$OUTDIR/bed/"
  rm -f "${cell}_fragments.tsv" "${cell}.bed"

  echo "Done: $cell"
done

ls "$OUTDIR/macs2_bigwigs"
