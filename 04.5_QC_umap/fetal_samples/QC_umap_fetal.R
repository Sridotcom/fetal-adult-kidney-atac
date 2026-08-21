library(Seurat)
library(ggplot2)
library(scDblFinder)
library(dplyr)

# Load merged Seurat object with doublet scores already added
seurat_obj <- readRDS("//wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/fetal_kidney_with_annotations_activity_final_2.rds")


suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(ggplot2); library(patchwork)
})

# Make sure cluster identities are set
stopifnot("seurat_clusters" %in% colnames(seurat_obj[[]]))
Idents(seurat_obj) <- "seurat_clusters"

# Only the 3 metrics you asked for


features_to_plot <- c("scDblFinder.score", "TSS.enrichment", "log10_unique_fragments")

# (Optional) limit to specific clusters:
# seurat_obj <- subset(seurat_obj, idents = c("0","1","2"))

# Build stacked violins (no jitter)
plots <- VlnPlot(
  seurat_obj,
  features = features_to_plot,
  group.by = "seurat_clusters",
  pt.size = 0,
  combine = FALSE
)

# Panel 3 is already log10
plots[[2]] <- plots[[2]] + labs(y = "log10_unique_fragments")

# Clean look
plots <- lapply(plots, function(p) {
  p + theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.position = "none"
  )
})

final_plot <- wrap_plots(plots, ncol = 1)
final_plot

ggsave("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/gene_activity_output/gene_activity_output/violins_dbl_tss_log10frags_by_cluster.pdf", final_plot, width = 8, height = 9)
