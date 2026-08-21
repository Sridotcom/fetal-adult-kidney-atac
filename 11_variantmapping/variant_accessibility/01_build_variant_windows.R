library(data.table)

variants <- fread("finemap_variants_MergedEpithelialPeaks_40bins_ukb_gsk_g3_rg_kf_egfr_creat_cys_susie10_pip05_250511PIPtoTable.txt")



window_size <- 500

variants_bed <- data.table(
    chr = variants$chr_hg38,
    start = pmax(0, variants$bp_hg38 - window_size),
    stop = variants$bp_hg38 + window_size,
    SNP = variants$SNP,
    susie10_PIP = variants$susie10_PIP,
    gwas_P = variants$gwas_P
)




fwrite(
    variants_bed[, .(chr, start, stop, SNP)],
    "variants_500bp_windows.bed",
    sep = "\t",
    col.names = FALSE
)
