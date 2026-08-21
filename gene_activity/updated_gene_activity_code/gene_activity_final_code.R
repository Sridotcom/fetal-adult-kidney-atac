library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(GenomicRanges)
library(GenomeInfoDb)
library(glue)
library(ggplot2)
library(AnnotationHub)

obj <- readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/gene_activity_output/adult_kidney_with_annotations_activity.rds")
outdir <- "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/gene_activity_output/gene_activity_output"
p1 <- DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle(glue("{dataset_name}: UMAP clusters"))

# Markers (fix IKZF1)
celltype_markers <- list("LMX1A", "MIXL1", "TCF12", "MYOG", "TEAD1", "EGR1", "ZNF148",
                         "NFIA", "HNF4A", "HNF4G", "HNF1B", "NR2F1", "RXRA",
                         "BACH1", "NFE2L2", "TFAP2B", "SNAI2", "MESP2", "TCF4",
                         "TFCP2L1", "GRHL1", "FOXP1", "FOXO1", "FOXN3", "BPTF",
                         "ZSCAN16", "STAT6", "KLF4", "EBF1", "SRF", "TFAP4", "ERG",
                         "ELK4", "GABPA", "RUNX1", "SPI1", "BCL11B", "ETV6"
)

DefaultAssay(obj) <- "ACTIVITY"
present_markers <- intersect(unlist(celltype_markers, use.names = FALSE),
                             rownames(obj[["ACTIVITY"]]))
cat("Markers found:", length(present_markers), "\n")

if (length(present_markers)) {
  genes_per_page <- 6
  pages <- split(present_markers, ceiling(seq_along(present_markers) / genes_per_page))
  
  # --- FeaturePlot pages (clamp extremes; softer palette) ---
  for (i in seq_along(pages)) {
    g <- FeaturePlot(
      obj, features = pages[[i]], reduction = "umap",
      min.cutoff = "q05", max.cutoff = "q95",     # clamp extreme values
      cols = c("grey90", "firebrick3"),
      ncol = 3, order = TRUE
    )
    ggsave(
      file.path(outdir, glue("{dataset_name}_geneactivity_markers_2_page{sprintf('%02d', i)}.pdf")),
      g, width = 10, height = 8
    )
  }
  
  # --- DotPlot (muted colors & smaller dots) ---
  library(scales)
  p <- DotPlot(
    obj,
    features = present_markers,
    assay = "ACTIVITY",
    scale = TRUE,                     # per-gene z-score for color mapping only
    dot.min = 0.05,                   # hide very tiny pct.exp
    dot.scale = 3,                    # smaller overall dots
    cols = c("grey90","royalblue3")
  ) + RotatedAxis() +
    scale_color_gradient2(
      low = "grey90", mid = "royalblue3", high = "navy",
      midpoint = 0, limits = c(-1.1, 1.1), oob = squish  # clamp color range
    ) +
    scale_size(
      range = c(0.3, 3.5), limits = c(0, 60), oob = squish  # compress big dots
    ) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  
  ggsave(
    file.path(outdir, glue("{dataset_name}_geneactivity_dotplot_2.pdf")),
    p, width = 12, height = 6
  )
}
