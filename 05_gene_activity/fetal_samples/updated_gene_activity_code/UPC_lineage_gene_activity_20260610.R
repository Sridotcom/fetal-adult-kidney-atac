#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(future)
  library(dplyr)
  library(glue)
  library(ggplot2)
  library(patchwork)
})

# --- Config ---
MEM_LIMIT  <- 60 * 1024^3
dataset_name <- "ATAC_Only"

base_dir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline"
obj <- readRDS("/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08_labelled_object_creation/final_output_object/fetal_atac_final_object_clustered.rds")

# --- Setup parallelization ---
plan("multicore", workers = as.numeric(Sys.getenv("NSLOTS", "1")))
options(future.globals.maxSize = MEM_LIMIT, future.seed = TRUE)
set.seed(1234)

# --- Output dir ---
outdir <- file.path(base_dir, "gene_activity/highlighted_marker_plots_new_UPC_lineage")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --- Set assay ---
if ("ACTIVITY" %in% Assays(obj)) {
  DefaultAssay(obj) <- "ACTIVITY"
} else {
  stop("ACTIVITY assay not found in obj.")
}

# --- Marker gene sets ---
new_markers <- list(
  "UPC" = c(
    "RET", "WNT11", "GFRA1", "ETV4", "ETV5", "SOX9", "LHX1"
  ),
  "Principal" = c(
    "AQP2", "TFCP2L1", "FXYD4", "SCNN1A", "SCNN1B", "SCNN1G",
    "AVPR2", "KRT8", "KRT18"
  ),
  "Urothelial" = c(
    "UPK3A", "UPK1B", "KRT5", "KRT13", "KRT19"
  )
)

# --- Check which markers are present ---
present <- rownames(obj[["ACTIVITY"]])

missing <- lapply(new_markers, function(v) setdiff(v, present))
missing_nonempty <- missing[lengths(missing) > 0]

if (length(missing_nonempty) > 0) {
  msg <- paste0(
    mapply(
      function(n, v) paste0(n, ": ", paste(v, collapse = ", ")),
      names(missing_nonempty),
      missing_nonempty
    ),
    collapse = " | "
  )
  message("Skipped missing features -> ", msg)
}

new_markers_present <- lapply(new_markers, function(v) v[v %in% present])
new_markers_present <- new_markers_present[lengths(new_markers_present) > 0]

if (length(new_markers_present) == 0) {
  stop("None of the UPC/Principal/Urothelial markers were found in ACTIVITY assay.")
}

# --- Create exactly 3 grouped PDF outputs ---
for (marker_group in names(new_markers_present)) {
  
  group_genes <- new_markers_present[[marker_group]]
  
  if (length(group_genes) == 0) next
  
  message("Creating PDF for ", marker_group, ": ",
          paste(group_genes, collapse = ", "))
  
  plot_list <- lapply(group_genes, function(gene) {
    FeaturePlot(
      obj,
      features = gene,
      reduction = "umap",
      cols = c("lightgrey", "firebrick"),
      pt.size = 1.2
    ) +
      ggtitle(gene) +
      theme(
        plot.title = element_text(hjust = 0.5)
      )
  })
  
  # choose layout
  n_cols <- if (length(plot_list) <= 4) 2 else 3
  n_rows <- ceiling(length(plot_list) / n_cols)
  
  combined_plot <- wrap_plots(plot_list, ncol = n_cols) +
    plot_annotation(
      title = glue("{dataset_name}: {marker_group} marker gene activity"),
      theme = theme(
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
      )
    )
  
  ggsave(
    filename = file.path(outdir, glue("{dataset_name}_featureplots_{marker_group}_markers.pdf")),
    plot = combined_plot,
    width = 5.5 * n_cols,
    height = 5.2 * n_rows
  )
}

message("Done. Saved 3 grouped PDFs to: ", outdir)
