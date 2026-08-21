library(Seurat)
library(Signac)

# -------------------------------
# 0. Load objects
# -------------------------------

adult <- readRDS(
  "/wynton/group/loeb/srivishal/adult_kidney/08_labelled_object_creation/adult_atac_final_object.rds"
)

fetal <- readRDS(
  "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08_labelled_object_creation/june_fetal_atac_final_object_clustered.rds"
)

DefaultAssay(fetal) <- "ATAC"
DefaultAssay(adult) <- "ATAC"

fraglist_fetal <- fetal@assays$ATAC@fragments
fraglist_adult <- adult@assays$ATAC@fragments


# -------------------------------
# 1. Fix fragment paths
# -------------------------------

fix_frag_path <- function(path, dataset = c("fetal", "adult")) {
  dataset <- match.arg(dataset)
  
  # Fix old protected path
  path <- gsub(
    "/wynton/protected/group/loeb",
    "/wynton/group/loeb",
    path,
    fixed = TRUE
  )
  
  # Remove accidental double slashes
  path <- gsub("//+", "/", path)
  
  # Fetal-specific path fixes
  if (dataset == "fetal") {
    path <- gsub(
      "/wynton/group/loeb/srivishal/srivishal/cellranger_outputs",
      "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs",
      path,
      fixed = TRUE
    )
    
    path <- gsub(
      "/wynton/group/loeb/srivishal/cellranger_outputs",
      "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs",
      path,
      fixed = TRUE
    )
  }
  
  # Adult-specific path fixes
  if (dataset == "adult") {
    path <- gsub(
      "/wynton/group/loeb/srivishal/srivishal/adult_kidney/cellranger_outputs",
      "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs",
      path,
      fixed = TRUE
    )
    
    path <- gsub(
      "/wynton/group/loeb/srivishal/cellranger_outputs",
      "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs",
      path,
      fixed = TRUE
    )
  }
  
  path <- gsub("//+", "/", path)
  
  return(path)
}

for (i in seq_along(fraglist_fetal)) {
  fraglist_fetal[[i]]@path <- fix_frag_path(
    fraglist_fetal[[i]]@path,
    dataset = "fetal"
  )
}

for (i in seq_along(fraglist_adult)) {
  fraglist_adult[[i]]@path <- fix_frag_path(
    fraglist_adult[[i]]@path,
    dataset = "adult"
  )
}


# -------------------------------
# 2. Remove known bad fragment paths
# -------------------------------

bad_paths <- c(
  "/wynton/group/loeb/srivishal/fetal_kidney/cellranger_outputs/5_11.2wk_illmn/outs/fragments.tsv.gz",
  "/wynton/group/loeb/srivishal/adult_kidney/cellranger_outputs/200707_cortex_scATAC_atac/outs/fragments.tsv.gz"
)

fraglist_fetal <- Filter(
  function(x) !(x@path %in% bad_paths),
  fraglist_fetal
)

fraglist_adult <- Filter(
  function(x) !(x@path %in% bad_paths),
  fraglist_adult
)


# -------------------------------
# 3. Put cleaned fragment lists back
# -------------------------------

fetal@assays$ATAC@fragments <- fraglist_fetal
adult@assays$ATAC@fragments <- fraglist_adult


# -------------------------------
# 4. Print fragment paths and index status
# -------------------------------

check_fragments <- function(obj, label) {
  fraglist <- obj@assays$ATAC@fragments
  
  cat("\n====================", label, "====================\n")
  cat("Number of fragment objects:", length(fraglist), "\n\n")
  
  for (i in seq_along(fraglist)) {
    path <- fraglist[[i]]@path
    index_path <- paste0(path, ".tbi")
    
    cat("Fragment", i, "\n")
    cat("Path:", path, "\n")
    cat("Fragment exists:", file.exists(path), "\n")
    cat("Index exists:", file.exists(index_path), "\n")
    cat("Fragment size:", ifelse(file.exists(path), file.info(path)$size, NA), "\n")
    cat("Index size:", ifelse(file.exists(index_path), file.info(index_path)$size, NA), "\n")
    cat("Number of cells in fragment object:", length(fraglist[[i]]@cells), "\n")
    cat("First few cells:\n")
    print(head(fraglist[[i]]@cells))
    cat("--------------------------------------------------\n")
  }
}

check_fragments(fetal, "FETAL")
check_fragments(adult, "ADULT")


# -------------------------------
# 5. Stop if any fragment/index is missing
# -------------------------------

all_fragments <- c(
  sapply(fetal@assays$ATAC@fragments, function(x) x@path),
  sapply(adult@assays$ATAC@fragments, function(x) x@path)
)

missing_fragments <- all_fragments[!file.exists(all_fragments)]
missing_indices <- all_fragments[!file.exists(paste0(all_fragments, ".tbi"))]

cat("\nMissing fragment files:\n")
print(missing_fragments)

cat("\nMissing index files:\n")
print(missing_indices)

if (length(missing_fragments) > 0) {
  stop("Some fragment files are missing. Fix paths before merging.")
}

if (length(missing_indices) > 0) {
  stop("Some fragment index .tbi files are missing. Run tabix before merging.")
}


# -------------------------------
# 6. Merge fetal + adult
# -------------------------------

combined <- merge(
  x = fetal,
  y = adult,
  add.cell.ids = c("fetal", "adult"),
  project = "Kidney_ATAC"
)


# -------------------------------
# 7. Add useful metadata after merge
# -------------------------------

combined$stage <- ifelse(
  grepl("^fetal_", colnames(combined)),
  "fetal",
  "adult"
)

if ("celltype_manual" %in% colnames(combined@meta.data)) {
  combined$celltype_stage <- paste(
    combined$celltype_manual,
    combined$stage,
    sep = "_"
  )
}


# -------------------------------
# 8. Save combined object
# -------------------------------

outdir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08.5_combining_objects"

if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}

outfile <- file.path(outdir, "fetal_adult_combined_june.rds")

saveRDS(combined, outfile)

cat("\nDONE: saved combined object to:\n")
cat(outfile, "\n")

cat("\nFinal combined object summary:\n")
print(combined)

cat("\nCell counts by stage:\n")
print(table(combined$stage))

if ("celltype_stage" %in% colnames(combined@meta.data)) {
  cat("\nCell counts by celltype_stage:\n")
  print(table(combined$celltype_stage))
}
