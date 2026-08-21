#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(future)
  library(dplyr)
  library(glue)
  library(ggplot2)
})

RESOLUTION <- 2.4
MEM_LIMIT  <- 60 * 1024^3

dataset_name <- "ATAC_Only"
base_dir <- "/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline"
obj <- readRDS(file.path(base_dir, "gene_activity/annotated_final_with_activity.rds"))

plan("multicore", workers = as.numeric(Sys.getenv("NSLOTS", "1")))
options(future.globals.maxSize = MEM_LIMIT, future.seed = TRUE)
set.seed(1234)

# ATAC Only: skip RNA/SCT
DefaultAssay(obj) <- "ATAC"
obj <- RunTFIDF(obj, verbose = FALSE)
obj <- FindTopFeatures(obj, min.cutoff = 5)
obj <- RunSVD(obj, reduction.name = "lsi", verbose = FALSE)
obj <- RunUMAP(obj, reduction = "lsi", dims = 2:30, reduction.name = "umap_atac")
obj <- FindNeighbors(obj, reduction = "lsi", dims = 2:30)
obj <- FindClusters(obj, resolution = RESOLUTION, algorithm = 3)

# Output directory
outdir <- file.path(base_dir, "gene_activity/atac_only_analysis")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Save object
saveRDS(obj, file.path(outdir, glue("{dataset_name}_processed_res{RESOLUTION}.rds")))

# Cluster stats
stats <- obj@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(cells = n(), .groups = "drop")
write.csv(stats, file = file.path(outdir, glue("{dataset_name}_cluster_stats.csv")), row.names = FALSE)

# Save cluster plot
p1 <- DimPlot(obj, reduction = "umap_atac", group.by = "seurat_clusters", label = TRUE) +
  ggtitle(glue("{dataset_name}: clusters (res = {RESOLUTION})"))
ggsave(file.path(outdir, glue("{dataset_name}_umap_clusters.pdf")), p1, width = 6, height = 5)

# Cell type markers from user
celltype_markers <- list(
  Nephron_Progenitor   = c("EYA1", "BMPER"),
  Podocyte             = c("MAFB", "NPHS2"),
  Parietal_Epithelial  = c("SIX2", "NPHS2", "CLDN1"),
  Proximal_Tubule      = c("HNF4A", "CUBN", "SLC34A1"),
  Thick_Ascending_Limb = c("UMOD"),
  DCT                  = c("SLC12A3"),
  Ureteric_Progenitor  = c("RET"),
  Principal_Cell       = c("RET", "AQP2", "FOXI1"),
  DmC                  = c("UPK1A"),
  Endothelium          = c("EGFL7", "PLVAP", "APLNR"),
  Immune               = c("IZKF1"),
  Stroma               = c("CD36", "PDGFRB", "PDGFRA", "DCN", "POSTN", "NTN1", "DKK2", "TBX18")
)

# Plot gene activity
DefaultAssay(obj) <- "ACTIVITY"
present_markers <- intersect(unlist(celltype_markers, use.names = FALSE), rownames(obj))
if (length(present_markers)) {
  genes_per_page <- 6
  pages <- split(present_markers, ceiling(seq_along(present_markers) / genes_per_page))
  for (i in seq_along(pages)) {
    ggsave(
      file.path(outdir, glue("{dataset_name}_geneactivity_markers_page{sprintf('%02d', i)}.pdf")),
      FeaturePlot(obj, features = pages[[i]], reduction = "umap_atac",
                  cols = c("lightgrey", "firebrick"), ncol = 3, order = TRUE),
      width = 10, height = 8
    )
  }
  ggsave(
    file.path(outdir, glue("{dataset_name}_geneactivity_dotplot.pdf")),
    DotPlot(obj, features = present_markers) + 
      RotatedAxis() + 
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)),
    width = 14, height = 6
  )
}

