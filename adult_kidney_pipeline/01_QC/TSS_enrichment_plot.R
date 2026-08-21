library(Seurat)
library(ggplot2)

A_200317_cortex = readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/200317_cortex_scATAC_atac/outs/200317_cortex_scATAC_atac_qc_seurat_obj.rds")
B_200707_cortex = readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/200707_cortex_scATAC_atac_qc_seurat_obj.rds")
C_200317_medulla = readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/200317_medulla_scATAC_atac/outs/200317_medulla_scATAC_atac_qc_seurat_obj.rds")
# Create violin plot for TSS enrichment with y-axis limit
tss_plot_200317_cortex <- VlnPlot(
  object = A_200317_cortex,                     # Replace with your object name if different
  features = "TSS.enrichment",
  pt.size = 0
) +
  scale_y_continuous(breaks = seq(0, 10, by = 1)) +
  coord_cartesian(ylim = c(0, 10))
  ggtitle("TSS Enrichment - 200317_cortex") +
  theme(axis.title.x = element_blank())

# Save plot
ggsave(
  filename = "200317_cortex_TSS_enrichment_violin.pdf",
  plot = tss_plot_200317_cortex,
  width = 5,
  height = 4,
  dpi = 300
)

tss_plot_200317_medulla <- VlnPlot(
  object = C_200317_medulla,                     # Replace with your object name if different
  features = "TSS.enrichment",
  pt.size = 0
) +
  scale_y_continuous(breaks = seq(0, 10, by = 1)) +
  coord_cartesian(ylim = c(0, 10)) +  # Limit y-axis
  ggtitle("TSS Enrichment - 200317_medulla") +
  theme(axis.title.x = element_blank())

# Save plot
ggsave(
  filename = "200317_medulla_TSS_enrichment_violin.pdf",
  plot = tss_plot_200317_medulla,
  width = 5,
  height = 4,
  dpi = 300
)

tss_plot_200707_cortex <- VlnPlot(
  object = B_200707_cortex,                     # Replace with your object name if different
  features = "TSS.enrichment",
  pt.size = 0
) +
  scale_y_continuous(breaks = seq(0, 10, by = 1)) +
  coord_cartesian(ylim = c(0, 10)) +  # Limit y-axis
  ggtitle("TSS Enrichment - 200707_cortex") +
  theme(axis.title.x = element_blank())

# Save plot
ggsave(
  filename = "200707_TSS_enrichment_violin.pdf",
  plot = tss_plot_200707_cortex,
  width = 5,
  height = 4,
  dpi = 300
)
