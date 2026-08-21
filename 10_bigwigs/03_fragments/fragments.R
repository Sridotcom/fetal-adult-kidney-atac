library(Signac)
library(Seurat)

obj <- readRDS("/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/08.5_combining_objects/output_folder/combined_fetal_adult_atac_celltype_stage.rds")

fragment_paths <- c(
  "10_17.6wk_illmn" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/10_17.6wk_illmn/outs/fragments.tsv.gz",
  "2_11.1wk_dnb" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/2_11.1wk_dnb/outs/fragments.tsv.gz",
  "4_11.3wk_dnb" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/4_11.3wk_dnb/outs/fragments.tsv.gz",
  "5_11.2wk_illmn" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/5_11.2wk_illmn/outs/fragments.tsv.gz",
  "7_17.5wk_dnb" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/7_17.5wk_dnb/outs/fragments.tsv.gz",
  "9_17.1wk_illmn" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/9_17.1wk_illmn/outs/fragments.tsv.gz",
  "1_10.6wk_dnb" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/1_10.6wk_dnb/outs/fragments.tsv.gz",
  "3_11.6wk_dnb" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/3_11.6wk_dnb/outs/fragments.tsv.gz",
  "5_11.2wk_dnb" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/5_11.2wk_dnb/outs/fragments.tsv.gz",
  "6_17.1wk_illmn" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/6_17.1wk_illmn/outs/fragments.tsv.gz",
  "7_17.5wk_illmn" = "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs/7_17.5wk_illmn/outs/fragments.tsv.gz",

  "200131_cortex_scATAC_2_atac" = "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200131_cortex_scATAC_2_atac/outs/fragments.tsv.gz",
  "200317_cortex_scATAC_atac" = "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200317_cortex_scATAC_atac/outs/fragments.tsv.gz",
  "200317_medulla_scATAC_atac" = "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200317_medulla_scATAC_atac/outs/fragments.tsv.gz",
  "200707_cortex_scATAC_atac" = "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/fragments.tsv.gz",
  "200707_medulla_scATAC_atac" = "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_medulla_scATAC_atac/outs/fragments.tsv.gz"
)

table(obj$orig.ident)
Idents(obj) <- obj$celltype_stage
cell_types <- unique(Idents(obj))

for (ct in cell_types) {

  cat("Processing:", ct, "\n")

  cells_ct <- WhichCells(obj, idents = ct)

  if (length(cells_ct) == 0) next

  frag_list <- list()

  for (s in names(fragment_paths)) {

    cells_sample <- intersect(
      cells_ct,
      colnames(obj)[obj$dataset == s]
    )

    if (length(cells_sample) == 0) next

    frag <- CreateFragmentObject(
      path = fragment_paths[s],
      cells = cells_sample,
      validate.fragments = FALSE
    )

    frag_list[[s]] <- frag
  }

  saveRDS(frag_list, paste0(ct, "_fragments.rds"))

  cat("Saved:", ct, "\n")
}
