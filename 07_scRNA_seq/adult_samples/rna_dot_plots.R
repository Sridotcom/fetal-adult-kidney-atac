library(Seurat)
library(Signac)
library(ggplot2)

fetal_atac <- readRDS(
  "/wynton/protected/group/loeb/srivishal/adult_kidney/07_scRNA_seq/results/fetal_atac_with_predicted_labels.rds"
)

DefaultAssay(fetal_atac) <- "ACTIVITY"


marker_panels <- list(

  Podocyte = c("NPHS1","NPHS2","WT1"),

  Parietal_Epithelial = c("CFH","VCAM1"),

  Proximal_Tubule = c("CDH2","LRP2","SLC5A2","CUBN","SLC34A1"),

  Thin_Limb = c("SOD3","LIX1","CRYAB","SLC44A5"),

  TAL_General = c("NELL1","ESRRB","EGF"),
  TAL_Extra   = c("SLC12A1","UMOD","DUSP9","CASR"),

  TAL_Medullary = c(
    "CLDN14","PROX1","MFSD4A","KCTD16","RAP1GAP","ANK2","CYFIP2"
  ),

  TAL_Cortical = c(
    "PPM1E","GP2","ENOX1","TMEM207","TMEM52B","CLDN16","WNK1"
  ),

  TAL_Adaptive = c("ITGB6","PROM1"),

  Distal_Convoluted_Tubule = c("SLC12A3"),

  Connecting_Tubule = c("CALB1","SLC8A1"),

  Principal_Cell = c("SCNN1G","AQP2"),

  Collecting_Duct_IC_A = c("AQP6","SLC4A1"),
  Collecting_Duct_IC_B = c("SLC26A4"),

  Endothelium = c("PECAM1","FLT1","PLVAP"),

  Stroma = c("PDGFRB","ACTA2","COL1A2","MYL9"),

  T_Cell = c("CD247","CD28","GZMA"),

  B_Cell = c("CD19","CD38","CD19", "CD79a", "CD79B", "MS4A1", "CD138", "PAX5", "CD22", "BANK1", "BLK", "MS4A1", "BACH2"),

  Myeloid = c("CSF1R","ITGAX","CD14","CD86")
)


plot_marker_panel <- function(panel_name, genes, obj, output_dir) {

  genes_present <- intersect(genes, rownames(obj[["ACTIVITY"]]))

  if (length(genes_present) == 0) {
    message(panel_name, ": no genes found in ACTIVITY assay")
    return(NULL)
  }

  p <- DotPlot(
    obj,
    features = genes_present,
    group.by = "predicted.id"
  ) + RotatedAxis() +
    ggtitle(paste0("Gene Activity: ", panel_name))

  ggsave(
    filename = paste0(output_dir, "/", panel_name, "_dotplot.pdf"),
    plot = p,
    width = 10,
    height = 6
  )

  return(p)
}


output_dir <- "/wynton/protected/group/loeb/srivishal/adult_kidney/grouped_dotplots"
dir.create(output_dir, showWarnings = FALSE)

plots <- lapply(
  names(marker_panels),
  function(n) plot_marker_panel(n, marker_panels[[n]], fetal_atac, output_dir)
)

print("Grouped dot plots saved successfully!")

