#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(future)
  library(dplyr)
  library(glue)
  library(ggplot2)
})

# --- Config ---
RESOLUTION <- 2.4
MEM_LIMIT  <- 60 * 1024^3
dataset_name <- "ATAC_Only"
base_dir <- "/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/"
obj <- readRDS(file.path(base_dir, "gene_activity/annotated_final_with_activity.rds"))

# Setup parallelization
plan("multicore", workers = as.numeric(Sys.getenv("NSLOTS", "1")))
options(future.globals.maxSize = MEM_LIMIT, future.seed = TRUE)
set.seed(1234)

# Output dir
outdir <- file.path(base_dir, "gene_activity/highlighted_marker_plots")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Define marker gene sets
original_markers <- c(
  "EYA1", "BMPER", "MAFB", "NPHS2", "SIX2", "CLDN1", "HNF4A", "CUBN", "SLC34A1",
  "UMOD", "SLC12A3", "RET", "AQP2", "FOXI1", "UPK1A", "EGFL7", "PLVAP", "APLNR",
  "IZKF1", "CD36", "PDGFRB", "PDGFRA", "DCN", "POSTN", "NTN1", "DKK2", "TBX18"
)

custom_markers <- c(
  # Immune
  "CD247", "CD28", "GZMA", "CD19", "CD38", "CSF1R", "ITGAX", "CD14", "CD86",
  # Other
  "WT1", "CFH", "CDH2", "LRP2", "SLC5A2", "CASR", "SCNN1G", "PECAM1", "SLC12A3"
)

DefaultAssay(obj) <- "ACTIVITY"
present_original <- intersect(original_markers, rownames(obj))
present_custom   <- intersect(custom_markers, rownames(obj))

# --- UMAPs for all genes combined ---
all_genes <- unique(c(present_original, present_custom))
for (gene in all_genes) {
  g <- FeaturePlot(obj, features = gene, reduction = "umap",
                   cols = c("lightgrey", "firebrick"), pt.size = 1.2) +
    ggtitle(glue("{dataset_name}: {gene}")) +
    theme(plot.title = element_text(hjust = 0.5))
  ggsave(file.path(outdir, glue("{dataset_name}_featureplot_{gene}.pdf")), g, width = 6.5, height = 5.5)
}

# --- Dot plot 1: Original markers ---
if (length(present_original)) {
  dot1 <- DotPlot(obj, features = present_original, assay = "ACTIVITY") +
  scale_color_gradientn(
    colors = c("lightgray", "firebrick"),
    values = scales::rescale(c(0.5, 1.5, 2.5)),  # Adjust where red starts
    limits = c(0, 2.5),
    oob = scales::squish
  ) +
  scale_size_area(
    max_size = 8,                  # Controls max dot size
    breaks = c(20, 60, 80),        # Customize size legend
    name = "Percent expressed"
  ) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    legend.position = "right"
  ) +
  RotatedAxis()

  ggtitle("Dot Plot: Original Marker Genes")

  ggsave(file.path(outdir, glue("{dataset_name}_dotplot_original_markers.pdf")), dot1, width = 14, height = 6)
}

# --- Dot plot 2: Custom immune + other markers ---
if (length(present_custom)) {
  dot2 <- DotPlot(obj, features = present_custom, assay = "ACTIVITY") +
  scale_color_gradientn(
    colors = c("lightgray", "firebrick"),
    values = scales::rescale(c(0.5, 1.5, 2.5)),  # Adjust where red starts
    limits = c(0, 2.5),
    oob = scales::squish
  ) +
  scale_size_area(
    max_size = 8,                  # Controls max dot size
    breaks = c(20, 60, 80),        # Customize size legend
    name = "Percent expressed"
  ) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    legend.position = "right"
  ) +
  RotatedAxis() +
  ggtitle("Dot Plot: Immune + Other Markers")

  ggsave(file.path(outdir, glue("{dataset_name}_dotplot_custom_immune_other.pdf")), dot2, width = 14, height = 6)
}

