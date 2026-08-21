#!/bin/bash
# Run this from inside your git repo clone on Wynton, AFTER you've
# pulled the latest (including the cellranger_outputs/raw_data removal).
#
# This merges the adult-only pipeline stages into the existing
# same-purpose folders, using the adult pipeline's own numbering
# (02_scDblfinder, 03_unified_peak_calling, 04_integration_merged,
# 04.5_QC_umap, 05_gene_activity, 07_scRNA_seq) as the canonical
# stage numbers, since that numbering already lines up with what
# exists at the top level under different names.
#
# Each merged stage gets a fetal_samples/ and adult_samples/
# subfolder so it's unambiguous which script applies to which
# dataset -- these are related but genuinely different pipelines
# run on different sample sets, not true duplicates.
#
# git mv preserves file history for every move.

set -e

cd "$(git rev-parse --show-toplevel)"  # make sure we're at the repo root

echo "=== Stage 01: QC ==="
mkdir -p 01_QC/fetal_samples
git mv 01_QC/9_17.1wk_illmn_QC.R 01_QC/fetal_samples/
git mv 01_QC/A_9_17.1wk_illmn_QC.sh 01_QC/fetal_samples/
git mv 01_QC/QC_code_all_samples.R 01_QC/fetal_samples/
git mv 01_QC/QC_code_all_samples.sh 01_QC/fetal_samples/
git mv adult_kidney_pipeline/01_QC 01_QC/adult_samples

echo "=== Stage 02: doublet removal (scDblfinder) ==="
mkdir -p 02_scDblfinder
git mv final_scldblfinder_scripts 02_scDblfinder/fetal_samples
git mv adult_kidney_pipeline/02_scDblfinder 02_scDblfinder/adult_samples

echo "=== Stage 03: unified peak calling ==="
mkdir -p 03_unified_peak_calling
git mv unified_peak_calling 03_unified_peak_calling/fetal_samples
git mv adult_kidney_pipeline/03_unified_peak_calling 03_unified_peak_calling/adult_samples

echo "=== Stage 04: integration ==="
mkdir -p 04_integration_merged
git mv integration_merged 04_integration_merged/fetal_samples
git mv adult_kidney_pipeline/04_integration_merged 04_integration_merged/adult_samples

echo "=== Stage 04.5: QC umap ==="
mkdir -p 04.5_QC_umap
git mv other_analyses/QC_umap 04.5_QC_umap/fetal_samples
git mv adult_kidney_pipeline/04.5_QC_umap 04.5_QC_umap/adult_samples

echo "=== Stage 05: gene activity ==="
mkdir -p 05_gene_activity
git mv gene_activity 05_gene_activity/fetal_samples
git mv adult_kidney_pipeline/05_gene_activity 05_gene_activity/adult_samples

echo "=== Stage 07: scRNA-seq ==="
mkdir -p 07_scRNA_seq
git mv rna_integration 07_scRNA_seq/fetal_samples
git mv adult_kidney_pipeline/07_scRNA_seq 07_scRNA_seq/adult_samples

echo ""
echo "=== Checking adult_kidney_pipeline is now empty (except .git bookkeeping) ==="
remaining=$(find adult_kidney_pipeline -mindepth 1 2>/dev/null || true)
if [ -n "$remaining" ]; then
  echo "NOT empty -- still contains:"
  echo "$remaining"
  echo "Stopping here without deleting adult_kidney_pipeline."
  echo "Check what's left above before removing it manually."
else
  rmdir adult_kidney_pipeline
  echo "Removed empty adult_kidney_pipeline directory."
fi

echo ""
echo "Done. Top-level folders now:"
ls -d */

echo ""
echo "Review with 'git status', then:"
echo "  git commit -m 'Merge adult-only pipeline stages into matching fetal stages'"
echo "  git push"
