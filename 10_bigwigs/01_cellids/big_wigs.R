library(Seurat)
library(Signac)
library(stringr)

# ── Paths ──────────────────────────────────────────────────────────────────
obj        <- readRDS("/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08.5_combining_objects/fetal_adult_combined_june.rds")
cellid_dir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/01_cellids/june_cellids"
dir.create(cellid_dir, recursive = TRUE, showWarnings = FALSE)

sanitize_name <- function(x) {
  x <- gsub(" ", "_", x)
  x <- gsub("[()]", "", x)
  x <- gsub("__+", "_", x)
  x <- gsub("_$", "", x)
  x
}

groups    <- unique(obj$celltype_stage)
groups    <- groups[!is.na(groups)]

cat("Groups found:\n"); print(groups)
cat("Total files to write:", length(groups), "\n")

for (grp in groups) {
  grp_safe <- sanitize_name(grp)

  idx           <- which(obj$celltype_stage == grp)
  samp_cells    <- colnames(obj)[idx]

  # Extract bare barcode — everything after the last "_atac_"
  bare_barcodes <- sub("^.*_atac_", "", samp_cells)

  outfile <- file.path(cellid_dir, grp_safe)
  write.table(bare_barcodes,
              file      = outfile,
              quote     = FALSE,
              row.names = FALSE,
              col.names = FALSE)

  cat("Written:", grp_safe, "| n =", length(bare_barcodes), "\n")
}

cat("Done! Total files:", length(groups), "\n")
