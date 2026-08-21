#!/usr/bin/env Rscript

# ===============================
# Script: convert_h5seurat_to_rds.R
# Purpose: Convert .h5Seurat file to .rds Seurat object
# Author: ChatGPT
# ===============================

# ---- 1. Load required libraries ----
cat("Loading libraries...\n")

suppressPackageStartupMessages({
  library(Seurat); library(SeuratDisk)
})


library(Seurat)
library(SeuratDisk)

# ---- 2. Define input and output paths ----
input_path <- "/wynton/protected/group/loeb/srivishal/adult_kidney/07_scRNA_seq
13234428-0cb8-49b9-bb86-861a9289a1be_WashU-Altos_KPMP-Biopsy_10X-R_01082024.h5Seurat"
output_path <- "/wynton/protected/group/loeb/srivishal/adult_kidney/07_scRNA_seq"
cat("Input file:\n", input_path, "\n")
cat("Output file:\n", output_path, "\n")

# ---- 3. Load the .h5Seurat file ----
cat("Loading .h5Seurat file into memory (this may take several minutes)...\n")

# Check file existence
if (!file.exists(input_path)) {
  stop("❌ ERROR: Input .h5Seurat file not found at: ", input_path)
}

# Try to load, catching memory errors
tryCatch({
  obj <- LoadH5Seurat(input_path)
  cat("✅ Successfully loaded .h5Seurat file.\n")
}, error = function(e) {
  cat("❌ ERROR: Could not load .h5Seurat file.\n")
  cat("Message:\n", e$message, "\n")
  quit(status = 1)
})

# ---- 4. Save as .rds ----
cat("Saving object as .rds...\n")
tryCatch({
  saveRDS(obj, file = output_path)
  cat("✅ Successfully saved Seurat object as .rds:\n", output_path, "\n")
}, error = function(e) {
  cat("❌ ERROR: Could not save .rds file.\n")
  cat("Message:\n", e$message, "\n")
  quit(status = 1)
})

# ---- 5. Verify ----
cat("Verifying saved object...\n")
test_obj <- readRDS(output_path)
cat("✅ Verification complete. Object loaded successfully from .rds.\n")

cat("\n🎉 Conversion complete!\n")
cat("File ready to transfer or load anywhere with:\n")
cat('   obj <- readRDS("biopsy_10x_rna.rds")\n')

