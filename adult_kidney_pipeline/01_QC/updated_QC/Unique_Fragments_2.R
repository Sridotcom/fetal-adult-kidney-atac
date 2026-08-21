# This code will try and create the TSS Enrichment x Unique Fragments plot

seurat_obj <- readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/QC_plots/200707_cortex_scATAC_atac_qc_seurat_obj.rds")


library(ggplot2)


library(Signac)

#fragments_path <- "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/fragments.tsv.gz"
# frag_counts <- CountFragments(fragments = fragments_path)

# Match barcode names
# rownames(frag_counts) <- frag_counts$CB

# Subset to barcodes in Seurat object
# frag_counts <- frag_counts[Cells(seurat_obj), ]

# Add the frequency count column
# seurat_obj$frequency_count <- frag_counts$frequency_count

new_plot <- ggplot(seurat_obj@meta.data, aes(x = log10(frequency_count), y = TSS.enrichment)) +
  geom_point(alpha = 0.3, size = 0.5, color = "darkblue") +
  geom_hline(yintercept = 3, linetype = "solid", color = "red") +
  geom_vline(xintercept = 3.6, linetype = "solid", color = "red") +
  coord_cartesian(ylim = c(0, 10)) +  # ← Restrict y-axis from 0 to 10
  theme_minimal() +
  labs(
    x = "log10(Frequency Count)",
    y = "TSS Enrichment Score",
    title = "TSS vs Unique Fragments (from CountFragments) - 200707_cortex"
  )

# saveRDS(seurat_obj, "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/200707_cortex_scATAC_qced_seurat_obj.rds")
ggsave(
  filename = "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/QC_plots/TSS_vs_Unique_Fragments_200707_cortex_scATAC_atac.pdf",
  plot = new_plot,
  width = 6,
  height = 5
)
print(new_plot)
