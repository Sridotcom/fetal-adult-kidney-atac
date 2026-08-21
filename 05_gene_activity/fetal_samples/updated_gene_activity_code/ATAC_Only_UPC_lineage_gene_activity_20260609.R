#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(future)
  library(dplyr)
  library(glue)
  library(ggplot2)
  library(scales)
})

# --- Config ---
RESOLUTION <- 2.4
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

# --- Define new marker gene sets ---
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
  stop("None of the new UPC/Principal/Urothelial markers were found in ACTIVITY assay.")
}

# Flatten marker list for UMAPs
all_new_genes <- unique(unlist(new_markers_present, use.names = FALSE))

message("Creating UMAPs for these genes:")
message(paste(all_new_genes, collapse = ", "))

# --- UMAP FeaturePlots for new markers ---
for (gene in all_new_genes) {
  
  g <- FeaturePlot(
    obj,
    features = gene,
    reduction = "umap",
    cols = c("lightgrey", "firebrick"),
    pt.size = 1.2
  ) +
    ggtitle(glue("{dataset_name}: {gene} gene activity")) +
    theme(
      plot.title = element_text(hjust = 0.5)
    )
  
  ggsave(
    file.path(outdir, glue("{dataset_name}_featureplot_{gene}.pdf")),
    g,
    width = 6.5,
    height = 5.5
  )
  
  ggsave(
    file.path(outdir, glue("{dataset_name}_featureplot_{gene}.png")),
    g,
    width = 6.5,
    height = 5.5,
    dpi = 300
  )
}

# --- Dot plot: all new markers together ---
flat_new_markers <- unique(unlist(new_markers_present, use.names = FALSE))

if (length(flat_new_markers) > 0) {
  
  dot_all <- DotPlot(
    obj,
    features = flat_new_markers,
    assay = "ACTIVITY"
  ) +
    scale_color_gradientn(
      colors = c("lightgray", "firebrick"),
      values = scales::rescale(c(0.5, 1.5, 2.5)),
      limits = c(0, 2.5),
      oob = scales::squish
    ) +
    scale_size_area(
      max_size = 8,
      breaks = c(20, 60, 80),
      name = "Percent expressed"
    ) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      legend.position = "right"
    ) +
    RotatedAxis() +
    ggtitle("Dot Plot: UPC, Principal, and Urothelial Markers")
  
  ggsave(
    file.path(outdir, glue("{dataset_name}_dotplot_UPC_Principal_Urothelial_markers.pdf")),
    dot_all,
    width = 14,
    height = 6
  )
  
  ggsave(
    file.path(outdir, glue("{dataset_name}_dotplot_UPC_Principal_Urothelial_markers.png")),
    dot_all,
    width = 14,
    height = 6,
    dpi = 300
  )
}

# --- Dot plots separated by marker group ---
for (marker_group in names(new_markers_present)) {
  
  group_genes <- new_markers_present[[marker_group]]
  
  if (length(group_genes) == 0) next
  
  dot_group <- DotPlot(
    obj,
    features = group_genes,
    assay = "ACTIVITY"
  ) +
    scale_color_gradientn(
      colors = c("lightgray", "firebrick"),
      values = scales::rescale(c(0.5, 1.5, 2.5)),
      limits = c(0, 2.5),
      oob = scales::squish
    ) +
    scale_size_area(
      max_size = 8,
      breaks = c(20, 60, 80),
      name = "Percent expressed"
    ) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      legend.position = "right"
    ) +
    RotatedAxis() +
    ggtitle(glue("Dot Plot: {marker_group} Markers"))
  
  ggsave(
    file.path(outdir, glue("{dataset_name}_dotplot_{marker_group}_markers.pdf")),
    dot_group,
    width = 10,
    height = 5.5
  )
  
  ggsave(
    file.path(outdir, glue("{dataset_name}_dotplot_{marker_group}_markers.png")),
    dot_group,
    width = 10,
    height = 5.5,
    dpi = 300
  )
}

message("Done. Saved new UPC/Principal/Urothelial marker UMAPs and dot plots to: ", outdir)
