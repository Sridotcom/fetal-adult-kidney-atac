# ============================================================
# EXPORT SAVED GC-MATCHED BACKGROUND PEAKS
# ============================================================

# Change this to the location of your motif-analysis output folder
OUTPUT_DIR <- "PT_fetal_vs_adult_motif_analysis"

# Full results RDS created by the original motif-enrichment script
RESULTS_RDS <- file.path(
  OUTPUT_DIR,
  "PT_fetal_vs_adult_complete_motif_results.rds"
)

# Check that the file exists
if (!file.exists(RESULTS_RDS)) {
  stop("Results RDS does not exist: ", RESULTS_RDS)
}

# Load the saved intermediate and final objects
results <- readRDS(RESULTS_RDS)

# Inspect the names stored in the RDS
print(names(results))

# Check that the background objects are present
required_objects <- c(
  "fetal_background",
  "adult_background"
)

missing_objects <- setdiff(
  required_objects,
  names(results)
)

if (length(missing_objects) > 0) {
  stop(
    "The following objects are missing from the results RDS: ",
    paste(missing_objects, collapse = ", ")
  )
}

# Extract the GC-matched background peaks
fetal_background <- results$fetal_background
adult_background <- results$adult_background

# Basic checks
cat(
  "Number of fetal GC-matched background peaks:",
  length(fetal_background),
  "\n"
)

cat(
  "Number of adult GC-matched background peaks:",
  length(adult_background),
  "\n"
)

cat("\nFirst fetal background peaks:\n")
print(head(fetal_background))

cat("\nFirst adult background peaks:\n")
print(head(adult_background))

# Remove exact duplicates, if any
fetal_background <- unique(fetal_background)
adult_background <- unique(adult_background)

# Save one genomic peak per line
write.table(
  fetal_background,
  file = file.path(
    OUTPUT_DIR,
    "fetal_PT_GC_matched_background_peaks.txt"
  ),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

write.table(
  adult_background,
  file = file.path(
    OUTPUT_DIR,
    "adult_PT_GC_matched_background_peaks.txt"
  ),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

# Optional: save as CSV files with a column heading
write.csv(
  data.frame(peak = fetal_background),
  file = file.path(
    OUTPUT_DIR,
    "fetal_PT_GC_matched_background_peaks.csv"
  ),
  row.names = FALSE,
  quote = FALSE
)

write.csv(
  data.frame(peak = adult_background),
  file = file.path(
    OUTPUT_DIR,
    "adult_PT_GC_matched_background_peaks.csv"
  ),
  row.names = FALSE,
  quote = FALSE
)

message(
  "Finished exporting background peaks to: ",
  normalizePath(OUTPUT_DIR)
)
