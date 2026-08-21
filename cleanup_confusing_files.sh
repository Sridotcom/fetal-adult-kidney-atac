#!/bin/bash
# Run this from inside your git repo clone on Wynton, after pulling
# the latest changes.
#
# This applies the SAFE, mechanical fixes from the code review:
#   - renames files whose names don't describe what they do
#   - deletes confirmed-stale/broken scratch files that are
#     superseded by a working version elsewhere in the repo
#   - fixes a handful of clear, unambiguous content bugs (broken
#     job-submission scripts pointing at a script name that no
#     longer exists, one comment referencing the wrong filename,
#     one genuinely malformed R string literal)
#
# It deliberately does NOT touch anything from the "needs your
# confirmation" list (the 05_gene_activity fetal/adult swap, the
# scDblfinder path-convention question, peak_calling.R's outdir
# mismatch, etc.) -- those need your own knowledge of what actually
# ran successfully, not a blind script.
#
# git mv/git rm preserve file history for every change.

set -e

cd "$(git rev-parse --show-toplevel)"

echo "=== Renaming remove_duplicate step to match its role, fixing its stale input filename ==="
git mv 11_variantmapping/remove_duplicate.R 11_variantmapping/03_dedupe_summary_rows_safetynet.R
git mv 11_variantmapping/remove_duplcate.sh 11_variantmapping/03_dedupe_summary_rows_safetynet.sh
sed -i 's/variant_accessibility_adult_fetal_summary\.tsv/variant_accessibility_adult_fetal_summary_june_FIXED.tsv/' \
  11_variantmapping/03_dedupe_summary_rows_safetynet.R
sed -i 's/Rscript remove_duplicate\.R/Rscript 03_dedupe_summary_rows_safetynet.R/' \
  11_variantmapping/03_dedupe_summary_rows_safetynet.sh

echo "=== Fixing broken variant-mapping launcher scripts (still called the old script name) ==="
sed -i \
  -e 's/#\$ -o variant_mapping\.log/#$ -o 01_build_variant_windows.log/' \
  -e 's/Rscript variant_mapping\.R/Rscript 01_build_variant_windows.R/' \
  11_variantmapping/variant_accessibility/01_build_variant_windows.sh
sed -i \
  -e 's/#\$ -o variant_mapping\.log/#$ -o 02_extract_bigwig_signal.log/' \
  -e 's/Rscript variant_mapping\.R/Rscript 02_extract_bigwig_signal.R/' \
  11_variantmapping/variant_accessibility/02_extract_bigwig_signal.sh

echo "=== Fixing stale upstream-script name in a motif_enrichment.R comment ==="
sed -i 's/02_archr_style_peak_calling\.R/archr_peakcalling.R/g' \
  09_peakcalling_kmeans/archr_peakcalling/motif_enrichment.R

echo "=== Fixing convert_h5.R (broken multi-line string literal + directory-not-a-file output path) ==="
cat > 07_scRNA_seq/adult_samples/convert_h5.R << 'EOF'
#!/usr/bin/env Rscript

# ===============================
# Script: convert_h5seurat_to_rds.R
# Purpose: Convert .h5Seurat file to .rds Seurat object
# ===============================

# ---- 1. Load required libraries ----
cat("Loading libraries...\n")

suppressPackageStartupMessages({
  library(Seurat); library(SeuratDisk)
})

# ---- 2. Define input and output paths ----
input_path <- file.path(
  "/wynton/protected/group/loeb/srivishal/adult_kidney/07_scRNA_seq",
  "13234428-0cb8-49b9-bb86-861a9289a1be_WashU-Altos_KPMP-Biopsy_10X-R_01082024.h5Seurat"
)
output_path <- file.path(
  "/wynton/protected/group/loeb/srivishal/adult_kidney/07_scRNA_seq",
  "biopsy_10x_rna.rds"
)
cat("Input file:\n", input_path, "\n")
cat("Output file:\n", output_path, "\n")

# ---- 3. Load the .h5Seurat file ----
cat("Loading .h5Seurat file into memory (this may take several minutes)...\n")

# Check file existence
if (!file.exists(input_path)) {
  stop("ERROR: Input .h5Seurat file not found at: ", input_path)
}

# Try to load, catching memory errors
tryCatch({
  obj <- LoadH5Seurat(input_path)
  cat("Successfully loaded .h5Seurat file.\n")
}, error = function(e) {
  cat("ERROR: Could not load .h5Seurat file.\n")
  cat("Message:\n", e$message, "\n")
  quit(status = 1)
})

# ---- 4. Save as .rds ----
cat("Saving object as .rds...\n")
tryCatch({
  saveRDS(obj, file = output_path)
  cat("Successfully saved Seurat object as .rds:\n", output_path, "\n")
}, error = function(e) {
  cat("ERROR: Could not save .rds file.\n")
  cat("Message:\n", e$message, "\n")
  quit(status = 1)
})

# ---- 5. Verify ----
cat("Verifying saved object...\n")
test_obj <- readRDS(output_path)
cat("Verification complete. Object loaded successfully from .rds.\n")

cat("\nConversion complete!\n")
cat("File ready to transfer or load anywhere with:\n")
cat('   obj <- readRDS("', output_path, '")\n', sep = "")
EOF

echo "=== Renaming files whose names don't describe what they do ==="
git mv 01_QC/adult_samples/cell_ranger_QC_single_file.R 01_QC/fetal_samples/10_17.6wk_illmn_QC.R
git mv 01_QC/adult_samples/cell_ranger_QC_single_file.sh 01_QC/fetal_samples/B_10_17.6wk_illmn_QC.sh
git mv 07_scRNA_seq/fetal_samples/rna_new_integration.R 07_scRNA_seq/fetal_samples/assign_manual_celltype_labels_fetal.R
git mv 07_scRNA_seq/fetal_samples/rna_new_integration.sh 07_scRNA_seq/fetal_samples/assign_manual_celltype_labels_fetal.sh
git mv 10_bigwigs/01_cellids/big_wigs.R 10_bigwigs/01_cellids/write_celltype_barcode_lists.R
git mv 10_bigwigs/01_cellids/big_wigs.sh 10_bigwigs/01_cellids/write_celltype_barcode_lists.sh
git mv 10_bigwigs/02_bigwigs/clean_code.sh 10_bigwigs/02_bigwigs/strip_sample_prefix_from_fetal_cellids.sh

echo "=== Deleting confirmed-stale/broken scratch files superseded elsewhere ==="
git rm 02_scDblfinder/fetal_samples/r_random.R
git rm 01_QC/adult_samples/cell_ranger.R
git rm 01_QC/adult_samples/cell_ranger.sh
git rm 01_QC/adult_samples/updated_QC/Unique_Fragments.R
git rm 01_QC/adult_samples/updated_QC/Unique_Fragments_2.R
git rm 01_QC/adult_samples/updated_QC/Unique_Fragments_2.sh
git rm 03_unified_peak_calling/fetal_samples/unified_peak_test.R
git rm 03_unified_peak_calling/fetal_samples/unified_peak_test.sh
git rm 04.5_QC_umap/fetal_samples/doublet_score_boundaries.R
git rm 08.5_combining_objects/fragment_building.sh
git rm 10_bigwigs/04_plots/adult/PT_adult_bdg_to_bw.sh
git rm 10_bigwigs/04_plots/ureteric_bud.sh
git rm 10_bigwigs/04_plots/fetal_creation.sh

echo ""
echo "Done. Review with 'git status' and 'git diff --cached', then:"
echo "  git commit -m 'Clean up confusing filenames and stale/broken scratch scripts'"
echo "  git push"
