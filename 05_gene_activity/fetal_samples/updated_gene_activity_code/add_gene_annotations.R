library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(GenomicRanges)
library(GenomeInfoDb)
library(glue)
library(ggplot2)
library(AnnotationHub)

obj <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/gene_activity_output/fetal_kidney_with_annotations_activity_final_2.rds")

output_dir <- "/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/gene_activity_output/"
dataset_name <- "Fetal_Final_2"
outdir <- file.path(output_dir, "gene_activity_output")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

p1 <- DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle(glue("{dataset_name}: UMAP clusters"))
ggsave(
  filename = file.path(outdir, "Fetal_Final_2_UMAP.pdf"),
  plot = p1
)


# Markers (fix IKZF1)
celltype_markers <- list(
  Nephron_Progenitor   = c("EYA1","BMPER"),
  Podocyte             = c("MAFB","NPHS2"),
  Parietal_Epithelial  = c("SIX2","NPHS2","CLDN1"),
  Proximal_Tubule      = c("HNF4A","CUBN","SLC34A1"),
  Thick_Ascending_Limb = c("UMOD"),
  DCT                  = c("SLC12A3"),
  Ureteric_Progenitor  = c("RET"),
  Principal_Cell       = c("RET","AQP2","FOXI1"),
  Urothelial           = c("UPK1A"),
  Endothelium          = c("EGFL7","PLVAP","APLNR"),
  Immune               = c("IKZF1"),
  Stroma               = c("CD36","PDGFRB","PDGFRA","DCN","POSTN","NTN1","DKK2","TBX18")
)

DefaultAssay(obj) <- "ACTIVITY"
present_markers <- intersect(unlist(celltype_markers, use.names = FALSE),
                             rownames(obj[["ACTIVITY"]]))
cat("Markers found:", length(present_markers), "\n")

if (length(present_markers)) {
  genes_per_page <- 6
  pages <- split(present_markers, ceiling(seq_along(present_markers) / genes_per_page))
  for (i in seq_along(pages)) {
    ggsave(
      file.path(outdir, glue("{dataset_name}_geneactivity_markers_page{sprintf('%02d', i)}.pdf")),
      FeaturePlot(obj, features = pages[[i]], reduction = "umap",
                  cols = c("lightgrey","firebrick"), ncol = 3, order = TRUE),
      width = 10, height = 8
    )
  }
  ggsave(
    file.path(outdir, glue("{dataset_name}_geneactivity_dotplot.pdf")),
    DotPlot(obj, features = present_markers) + RotatedAxis() +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)),
    width = 14, height = 6
  )
}
