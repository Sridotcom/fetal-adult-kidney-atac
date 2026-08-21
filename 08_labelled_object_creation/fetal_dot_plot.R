library(Seurat)
library(Signac)
library(ggplot2)

fetal_atac <- readRDS(
  "/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/08_labelled_object_creation/fetal_atac_final_object_clustered.rds"
)

DefaultAssay(fetal_atac) <- "ACTIVITY"

# ONE combined marker panel with your updated genes
marker_panels <- list(

  "All_Cell_Types" = c(

    # NPC
    "CITED1", "SIX2",

    # Transitional Cell
    "WNT4", "PAX2",

    # PT
    "SLC3A1", "HNF4A",

    # LOH
    "UMOD", "SLC12A1",

    # Immature DT
    "TMEM52B", "POU3F3",

    # Distal Tubule
    "GATA3",

    # Ureteric Bud
    "WNT9B", "AQP2",

    # Stromal
    "PDGFRA", "MEIS1", "MYH11",

    # Endothelial
    "PECAM1", "CDH5",

    # Immune
    "CD86", "CD14", "ITGAX", "CSF1R", "CD79A",

    # PEC check
    "CLDN1", "AKAP12"
  )
)


plot_marker_panel <- function(panel_name, genes, obj, output_dir) {

  genes_present <- intersect(genes, rownames(obj[["ACTIVITY"]]))

  if (length(genes_present) == 0) {
    message(panel_name, ": no genes found in ACTIVITY assay")
    return(NULL)
  }

  message(paste0(
    panel_name, ": ", length(genes_present),
    " genes found - ", paste(genes_present, collapse = ", ")
  ))

  p <- DotPlot(
    obj,
    features = genes_present,
    group.by = "celltype_manual"
  ) +
    RotatedAxis() +
    ggtitle("Gene Activity Dot Plot (All Cell Types)") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(hjust = 0.5)
    )

  ggsave(
    filename = paste0(output_dir, "/combined_marker_dotplot_all_celltypes.pdf"),
    plot = p,
    width = 16,
    height = 6
  )

  return(p)
}


output_dir <- "/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/08_labelled_object_creation/grouped_plots/updated"

dir.create(output_dir, showWarnings = FALSE)

plots <- lapply(
  names(marker_panels),
  function(n) plot_marker_panel(n, marker_panels[[n]], fetal_atac, output_dir)
)

print("Combined dot plot saved successfully!")
print(paste0("Output directory: ", output_dir))
