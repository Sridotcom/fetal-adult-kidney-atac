library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(GenomicRanges)
library(GenomeInfoDb)
library(glue)
library(ggplot2)
library(AnnotationHub)

obj <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/gene_activity_output/fetal_kidney_with_annotations_activity_final_2.rds")
outdir <- "/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/gene_activity_output/"


# Markers (fix IKZF1)
epithelial_markers <- unique(c(
  "NPHS2", "NPHS1", "WT1", "CFH", "VCAM1", "CDH2", "LRP2", "SLC5A2", "CUBN",
  "SLC34A1", "SOD3", "LIX1", "CRYAB", "SLC44A5", "SLC12A1", "UMOD", "DUSP9",
  "CASR", "SLC12A3", "CALB1", "SLC8A1", "SCNN1G", "AQP2", "AQP6", "SLC4A1", "SLC26A4"
))

other_markers <- c(
  "PECAM1", "FLT1", "PLVAP", "PDGFRB", "ACTA2", "COL1A2", "MYL9",
  "CD247", "CD28", "GZMA", "CD19", "CD38", "CSF1R", "ITGAX", "CD14", "CD86"
)

DefaultAssay(obj) <- "ACTIVITY"


library(scales)
p <- DotPlot(
  obj, features = epithelial_markers, assay = "ACTIVITY",
  scale = TRUE,          # color will use z-scores per gene
  dot.min = 0.001,       # show any non-zero % expressing
  dot.scale = 3
) + RotatedAxis()

# Diagnose distribution to pick a sensible cap for color
upper <- as.numeric(quantile(p$data$avg.exp.scaled, 0.98, na.rm = TRUE))

# Color: only positives get color; ≤0 are grey
p <- p +
  scale_color_gradient(
    limits = c(0, upper),
    low = "grey90", high = "navy",
    oob = scales::squish
  ) +
  # Size: make large % really visible but cap extremes
  scale_size(range = c(0.6, 8), limits = c(0, 60)) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

  ggsave(
    file.path(outdir, glue("epithelial_geneactivity_dotplot_2.pdf")),
    p, width = 12, height = 6
  )

  s <- DotPlot(
    obj, features = other_markers, assay = "ACTIVITY",
    scale = TRUE,          # color will use z-scores per gene
    dot.min = 0.001,       # show any non-zero % expressing
    dot.scale = 3
  ) + RotatedAxis()
  
  # Diagnose distribution to pick a sensible cap for color
  upper <- as.numeric(quantile(p$data$avg.exp.scaled, 0.98, na.rm = TRUE))
  
  # Color: only positives get color; ≤0 are grey
  s <- s +
    scale_color_gradient(
      limits = c(0, upper),
      low = "grey90", high = "navy",
      oob = scales::squish
    ) +
    # Size: make large % really visible but cap extremes
    scale_size(range = c(0.6, 8), limits = c(0, 60)) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  
  ggsave(
    file.path(outdir, glue("other_geneactivity_dotplot_2.pdf")),
    p, width = 12, height = 6
  )
