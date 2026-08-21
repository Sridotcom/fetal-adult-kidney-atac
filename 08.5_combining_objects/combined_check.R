# This code is just to check if the combining of the objects worked properly (column names, cell types, etc)

library(Seurat)
library(Signac)

# -----------------------------
# 1. Load the combined object
# -----------------------------
obj <- readRDS(
  "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08.5_combining_objects/fetal_adult_combined_june.rds"
)

cat("Combined object loaded successfully.\n")
cat("Number of cells:", ncol(obj), "\n")
cat("Number of features in active assay:", nrow(obj), "\n\n")


# -----------------------------
# 2. Show all metadata columns
# -----------------------------
cat("========================================\n")
cat("METADATA COLUMNS\n")
cat("========================================\n")

print(colnames(obj@meta.data))


# -----------------------------
# 3. Check that expected columns exist
# -----------------------------
expected_columns <- c(
  "celltype_manual",
  "celltype_stage",
  "stage",
  "seurat_clusters"
)

missing_columns <- setdiff(
  expected_columns,
  colnames(obj@meta.data)
)

if (length(missing_columns) > 0) {
  cat("\nWARNING: These expected metadata columns are missing:\n")
  print(missing_columns)
} else {
  cat("\nAll expected metadata columns are present.\n")
}


# -----------------------------
# 4. Inspect manual cell types
# -----------------------------
if ("celltype_manual" %in% colnames(obj@meta.data)) {

  cat("\n========================================\n")
  cat("UNIQUE CELLTYPE_MANUAL LABELS\n")
  cat("========================================\n")

  manual_labels <- sort(
    unique(as.character(obj$celltype_manual)),
    na.last = TRUE
  )

  print(manual_labels)

  cat("\n========================================\n")
  cat("CELL COUNTS BY CELLTYPE_MANUAL\n")
  cat("========================================\n")

  manual_counts <- sort(
    table(obj$celltype_manual, useNA = "ifany"),
    decreasing = TRUE
  )

  print(manual_counts)

  cat("\nNumber of cells with missing celltype_manual labels:",
      sum(is.na(obj$celltype_manual)), "\n")
}


# -----------------------------
# 5. Inspect cell type + stage names
# -----------------------------
if ("celltype_stage" %in% colnames(obj@meta.data)) {

  cat("\n========================================\n")
  cat("UNIQUE CELLTYPE_STAGE LABELS\n")
  cat("========================================\n")

  stage_labels <- sort(
    unique(as.character(obj$celltype_stage)),
    na.last = TRUE
  )

  print(stage_labels)

  cat("\n========================================\n")
  cat("CELL COUNTS BY CELLTYPE_STAGE\n")
  cat("========================================\n")

  stage_counts <- sort(
    table(obj$celltype_stage, useNA = "ifany"),
    decreasing = TRUE
  )

  print(stage_counts)

  cat("\nNumber of cells with missing celltype_stage labels:",
      sum(is.na(obj$celltype_stage)), "\n")
}


# -----------------------------
# 6. Compare cell types by stage
# -----------------------------
if (
  all(c("celltype_manual", "stage") %in%
      colnames(obj@meta.data))
) {

  cat("\n========================================\n")
  cat("CELLTYPE BY STAGE TABLE\n")
  cat("========================================\n")

  celltype_by_stage <- table(
    Celltype = obj$celltype_manual,
    Stage = obj$stage,
    useNA = "ifany"
  )

  print(celltype_by_stage)
}


# -----------------------------
# 7. Check cluster assignments
# -----------------------------
if (
  all(c("seurat_clusters", "celltype_manual") %in%
      colnames(obj@meta.data))
) {

  cat("\n========================================\n")
  cat("CLUSTER TO CELLTYPE TABLE\n")
  cat("========================================\n")

  cluster_celltype_table <- table(
    Cluster = obj$seurat_clusters,
    Celltype = obj$celltype_manual,
    useNA = "ifany"
  )

  print(cluster_celltype_table)
}


# -----------------------------
# 8. Print celltype_stage labels
#    in copy-paste-ready R format
# -----------------------------
if ("celltype_stage" %in% colnames(obj@meta.data)) {

  valid_stage_labels <- sort(
    unique(
      as.character(
        obj$celltype_stage[
          !is.na(obj$celltype_stage)
        ]
      )
    )
  )

  cat("\n========================================\n")
  cat("COPY-PASTE-READY ORDERED LIST\n")
  cat("========================================\n")

  dput(valid_stage_labels)
}


# -----------------------------
# 9. Save summaries to text files
# -----------------------------
summary_outdir <- paste0(
  "/wynton/group/loeb/srivishal/fetal_kidney/",
  "full_atac_pipeline/08.5_combining_objects/",
  "combined_object_metadata_summary"
)

dir.create(
  summary_outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

writeLines(
  colnames(obj@meta.data),
  file.path(summary_outdir, "metadata_column_names.txt")
)

if ("celltype_manual" %in% colnames(obj@meta.data)) {

  write.table(
    data.frame(
      celltype_manual = names(manual_counts),
      cell_count = as.integer(manual_counts)
    ),
    file.path(
      summary_outdir,
      "cell_counts_by_celltype_manual.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

if ("celltype_stage" %in% colnames(obj@meta.data)) {

  write.table(
    data.frame(
      celltype_stage = names(stage_counts),
      cell_count = as.integer(stage_counts)
    ),
    file.path(
      summary_outdir,
      "cell_counts_by_celltype_stage.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  writeLines(
    valid_stage_labels,
    file.path(
      summary_outdir,
      "unique_celltype_stage_names.txt"
    )
  )
}

if (
  exists("celltype_by_stage") &&
  is.matrix(celltype_by_stage)
) {

  write.table(
    celltype_by_stage,
    file.path(
      summary_outdir,
      "celltype_by_stage_table.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )
}

cat("\n========================================\n")
cat("DONE\n")
cat("========================================\n")
cat("Summary files saved to:\n")
cat(summary_outdir, "\n")





