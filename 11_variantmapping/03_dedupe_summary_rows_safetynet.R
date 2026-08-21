library(data.table)

summary <- fread("variant_accessibility_adult_fetal_summary_june_FIXED.tsv")

# remove only fully identical rows
summary_unique <- unique(summary)

# save cleaned table
fwrite(
    summary_unique,
    "variant_accessibility_adult_fetal_summary_exactdedup.tsv",
    sep = "\t"
)

cat("Original rows:", nrow(summary), "\n")
cat("After removing exact duplicates:", nrow(summary_unique), "\n")
