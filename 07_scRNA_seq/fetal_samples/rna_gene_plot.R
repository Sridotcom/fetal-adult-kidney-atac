# ---- Libraries ----
library(Seurat)
library(ggplot2)

# ---- Load object ----
fetal_atac <- readRDS("/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/integrated_analysis_2025-07-20/fetal_atac_labeled_updated.rds")

# ---- 0) Point to gene-activity assay and normalize once ----
if ("ACTIVITY" %in% Assays(fetal_atac)) {
  DefaultAssay(fetal_atac) <- "ACTIVITY"
} else {
  stop("ACTIVITY assay not found in 'fetal_atac'.")
}

fetal_atac <- NormalizeData(fetal_atac, assay = "ACTIVITY", verbose = FALSE)

# ---- 1) Choose grouping on x-axis ----
grouping_col <- "seurat_clusters"

if (!grouping_col %in% colnames(fetal_atac@meta.data)) {
  stop(paste0("Grouping column '", grouping_col, "' not found in fetal_atac@meta.data."))
}

# ---- 2) Output directory ----
outdir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/integrated_analysis_2025-07-20/gene_activity_output"

if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
}

# ---- 3) Main broad marker panels ----
# Keeping this broad plot less crowded.
# UPC, Principal, and Urothelial are handled separately below.

markers_main <- list(
  "Immune"      = c("IL1B", "CD79A"),
  "Vasculature" = c("CDH5", "PECAM1"),
  "Stroma"     = c("REN", "MYH11", "MEIS1", "PDGFRA"),
  "Ureteric"   = c("KRT18", "S100A6"),
  "CNT"        = c("CALB1", "AQP3", "AQP2", "TMEM213"),
  "DCT"        = c("SLC12A3", "GATA3", "TMEM52B"),
  "LOH/MD"     = c("NOS1", "SLC12A1", "UMOD"),
  "PT"         = c("LGALS2", "SLC3A1", "HNF4A"),
  "Pod"        = c("PODXL", "MAFB"),
  "PEC"        = c("CLDN1", "AKAP12"),
  "Induced"    = c("WNT4", "PAX2"),
  "NPC"        = c("SIX2", "CITED1")
)

# ---- 4) Helper function to make grouped DotPlot safely ----
# This handles repeated genes across panels by creating unique feature IDs.

make_grouped_dotplot <- function(
  seurat_obj,
  markers_list,
  assay_name = "ACTIVITY",
  grouping_col = "seurat_clusters",
  plot_title = NULL
) {
  
  present <- rownames(seurat_obj[[assay_name]])
  
  # Report missing features
  missing <- lapply(markers_list, function(v) setdiff(v, present))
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
  
  # Keep only present genes
  markers_list <- lapply(markers_list, function(v) v[v %in% present])
  markers_list <- markers_list[lengths(markers_list) > 0]
  
  if (length(markers_list) == 0) {
    stop("No requested markers found in assay: ", assay_name)
  }
  
  # Build DotPlot data panel-by-panel
  dotplot_dfs <- list()
  
  for (panel_name in names(markers_list)) {
    panel_features <- markers_list[[panel_name]]
    
    dp <- DotPlot(
      seurat_obj,
      features  = panel_features,
      assay     = assay_name,
      dot.scale = 6,
      col.min   = 0,
      group.by  = grouping_col,
      cols      = c("lightgrey", "red")
    )
    
    df_panel <- dp$data
    df_panel$panel <- panel_name
    
    # Unique feature ID so repeated genes can appear in multiple panels
    df_panel$feature_panel <- paste(panel_name, df_panel$features.plot, sep = "__")
    
    dotplot_dfs[[panel_name]] <- df_panel
  }
  
  df <- do.call(rbind, dotplot_dfs)
  
  # Preserve panel order
  df$panel <- factor(df$panel, levels = names(markers_list))
  
  # Preserve feature order within each panel
  feature_order <- unlist(
    lapply(names(markers_list), function(panel_name) {
      paste(panel_name, rev(markers_list[[panel_name]]), sep = "__")
    }),
    use.names = FALSE
  )
  
  df$feature_panel <- factor(df$feature_panel, levels = feature_order)
  
  # Rebuild plot
  p <- ggplot(df, aes(x = id, y = feature_panel)) +
    geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
    scale_size(range = c(0, 6)) +
    scale_color_gradient(low = "lightgrey", high = "red") +
    scale_y_discrete(labels = function(x) sub(".*__", "", x)) +
    facet_grid(rows = vars(panel), scales = "free_y", space = "free_y") +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      strip.background = element_rect(fill = "grey95"),
      strip.text.y = element_text(face = "bold"),
      axis.title.x = element_blank(),
      axis.title.y = element_blank()
    )
  
  if (!is.null(plot_title)) {
    p <- p + ggtitle(plot_title)
  }
  
  return(list(
    plot = p,
    data = df,
    markers_used = markers_list
  ))
}

# ---- 5) Make and save main broad dot plot ----
main_result <- make_grouped_dotplot(
  seurat_obj   = fetal_atac,
  markers_list = markers_main,
  assay_name   = "ACTIVITY",
  grouping_col = grouping_col,
  plot_title   = "Fetal ATAC gene activity markers by Seurat cluster"
)

p_main <- main_result$plot
df_main <- main_result$data

n_groups_main <- length(unique(df_main$id))
n_features_main <- length(unique(df_main$feature_panel))

height_main <- max(8, 0.28 * n_features_main + 3)
width_main  <- max(12, 0.45 * max(1, n_groups_main) + 6)

ggsave(
  file.path(outdir, "fetal_atac_dotplot_main_markers_seurat_clusters.pdf"),
  p_main,
  width = width_main,
  height = height_main,
  limitsize = FALSE
)

ggsave(
  file.path(outdir, "fetal_atac_dotplot_main_markers_seurat_clusters.png"),
  p_main,
  width = width_main,
  height = height_main,
  dpi = 300,
  limitsize = FALSE
)

message("Saved main marker plot to: ", outdir)

# ---- 6) Separate focused plot: UPC and differentiated ureteric/collecting duct lineages ----
markers_upc_lineage <- list(
  "UPC"        = c("RET", "WNT11", "GFRA1", "ETV4", "ETV5", "SOX9", "LHX1"),
  "Ureteric"   = c("KRT18", "S100A6"),
  "Principal"  = c("AQP2", "TFCP2L1", "FXYD4", "SCNN1A", "SCNN1B", "SCNN1G", "AVPR2", "KRT8", "KRT18"),
  "Urothelial" = c("UPK3A", "UPK1B", "KRT5", "KRT13", "KRT19")
)

upc_result <- make_grouped_dotplot(
  seurat_obj   = fetal_atac,
  markers_list = markers_upc_lineage,
  assay_name   = "ACTIVITY",
  grouping_col = grouping_col,
  plot_title   = "UPC and differentiated ureteric/collecting duct lineage markers"
)

p_upc <- upc_result$plot
df_upc <- upc_result$data

n_groups_upc <- length(unique(df_upc$id))
n_features_upc <- length(unique(df_upc$feature_panel))

height_upc <- max(6, 0.35 * n_features_upc + 3)
width_upc  <- max(10, 0.45 * max(1, n_groups_upc) + 6)

ggsave(
  file.path(outdir, "fetal_atac_dotplot_UPC_lineage_seurat_clusters.pdf"),
  p_upc,
  width = width_upc,
  height = height_upc,
  limitsize = FALSE
)

ggsave(
  file.path(outdir, "fetal_atac_dotplot_UPC_lineage_seurat_clusters.png"),
  p_upc,
  width = width_upc,
  height = height_upc,
  dpi = 300,
  limitsize = FALSE
)

message("Saved UPC-lineage plot to: ", outdir)

# ---- 7) Final message ----
message("Done.")
message("Main plot files:")
message("  ", file.path(outdir, "fetal_atac_dotplot_main_markers_seurat_clusters.pdf"))
message("  ", file.path(outdir, "fetal_atac_dotplot_main_markers_seurat_clusters.png"))
message("UPC-lineage plot files:")
message("  ", file.path(outdir, "fetal_atac_dotplot_UPC_lineage_seurat_clusters.pdf"))
message("  ", file.path(outdir, "fetal_atac_dotplot_UPC_lineage_seurat_clusters.png"))
