#!/usr/bin/env Rscript
# Two-pass FACETS analysis (purity/ploidy baseline fit + high-sensitivity CNV segmentation).

suppressPackageStartupMessages(library(facets))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 11) {
    stop("Usage: run_facets.R <pileup_gz> <out_dir> <pair_id> <genome_build> <purity_cval> <hisens_cval> <ndepth> <het_thresh> <snp_nbhd> <min_nhet> <seed>")
}

pileup_file <- args[1]
out_dir     <- args[2]
pair_id     <- args[3]
gbuild      <- args[4]
purity_cval <- as.numeric(args[5])
hisens_cval <- as.numeric(args[6])
ndepth      <- as.numeric(args[7])
het_thresh  <- as.numeric(args[8])
snp_nbhd    <- as.numeric(args[9])
min_nhet    <- as.numeric(args[10])
seed        <- as.integer(args[11])

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)

message("Reading SNP pileup matrix: ", pileup_file)
rcmat <- readSnpMatrix(pileup_file)

# Auto-detect hg19 vs hg38 when coordinates exceed GRCh38 chr1/chr2 lengths
chr_clean <- sub("^chr", "", as.character(rcmat[, 1]), ignore.case = TRUE)
max_chr1 <- suppressWarnings(max(rcmat[chr_clean == "1", 2], na.rm = TRUE))
max_chr2 <- suppressWarnings(max(rcmat[chr_clean == "2", 2], na.rm = TRUE))
if (gbuild == "auto") {
    gbuild <- if ((is.finite(max_chr1) && max_chr1 > 248956422) || (is.finite(max_chr2) && max_chr2 > 242193529)) "hg19" else "hg38"
    message("Auto-detected genome build: ", gbuild)
} else if (gbuild == "hg38" && ((is.finite(max_chr1) && max_chr1 > 248956422) || (is.finite(max_chr2) && max_chr2 > 242193529))) {
    message("Pileup coordinates exceed GRCh38 chromosome lengths; switching gbuild from hg38 to hg19")
    gbuild <- "hg19"
}

init_cval <- min(25, hisens_cval)
message(sprintf("Pre-processing sample (gbuild=%s, ndepth=%g, het.thresh=%g, snp.nbhd=%g, init_cval=%g)",
                gbuild, ndepth, het_thresh, snp_nbhd, init_cval))
xx <- preProcSample(
    rcmat,
    ndepth = ndepth,
    het.thresh = het_thresh,
    snp.nbhd = snp_nbhd,
    cval = init_cval,
    gbuild = gbuild,
    hetscale = TRUE,
    unmatched = FALSE
)

# Pass 1: broad segmentation for stable purity, ploidy, and dipLogR estimation
message("Running Pass 1 (purity/ploidy) with cval=", purity_cval)
oo_purity <- procSample(xx, cval = purity_cval, min.nhet = min_nhet)
fit_purity <- emcncf(oo_purity)

# Pass 2: high-sensitivity segmentation anchored to Pass 1 dipLogR
message("Running Pass 2 (high-sensitivity) with cval=", hisens_cval, ", dipLogR=", round(oo_purity$dipLogR, 4))
oo_hisens <- procSample(xx, cval = hisens_cval, min.nhet = min_nhet, dipLogR = oo_purity$dipLogR)
fit_hisens <- emcncf(oo_hisens)

classify_segments <- function(cncf_df) {
    df <- as.data.frame(cncf_df, stringsAsFactors = FALSE)
    df$length_bp <- df$end - df$start + 1
    df$major_cn <- ifelse(!is.na(df$tcn.em) & !is.na(df$lcn.em), df$tcn.em - df$lcn.em, NA_integer_)
    df$cn_state <- ifelse(is.na(df$tcn.em), "UNDETERMINED",
                   ifelse(df$tcn.em == 0, "HOMDEL",
                   ifelse(df$tcn.em == 1, "HETLOSS_LOH",
                   ifelse(df$tcn.em == 2 & !is.na(df$lcn.em) & df$lcn.em == 0, "CN_LOH",
                   ifelse(df$tcn.em == 2, "DIPLOID",
                   ifelse(df$tcn.em <= 4, "GAIN", "AMP"))))))
    df
}

seg_purity <- classify_segments(fit_purity$cncf)
seg_hisens <- classify_segments(fit_hisens$cncf)

autosomes <- seg_hisens[seg_hisens$chrom %in% 1:22 & !is.na(seg_hisens$tcn.em), , drop = FALSE]
total_auto_bp <- sum(as.numeric(autosomes$length_bp))
altered_bp <- sum(as.numeric(autosomes$length_bp[autosomes$cn_state != "DIPLOID"]))
loh_bp <- sum(as.numeric(autosomes$length_bp[!is.na(autosomes$lcn.em) & autosomes$lcn.em == 0 & autosomes$tcn.em > 0]))

fga <- if (total_auto_bp > 0) altered_bp / total_auto_bp else NA_real_
frac_loh <- if (total_auto_bp > 0) loh_bp / total_auto_bp else NA_real_
flags_txt <- if (length(oo_purity$flags) > 0) paste(oo_purity$flags, collapse = "; ") else "none"

# Prefer Pass 1 purity/ploidy (broad baseline), fallback to Pass 2 if Pass 1 purity is NA
est_purity <- if (!is.na(fit_purity$purity)) fit_purity$purity else fit_hisens$purity
est_ploidy <- if (!is.na(fit_purity$ploidy)) fit_purity$ploidy else fit_hisens$ploidy

summary_df <- data.frame(
    sample_id = pair_id,
    genome_build = gbuild,
    purity = round(est_purity, 4),
    ploidy = round(est_ploidy, 4),
    dipLogR = round(oo_purity$dipLogR, 4),
    purity_hisens_fit = round(fit_hisens$purity, 4),
    ploidy_hisens_fit = round(fit_hisens$ploidy, 4),
    loglik = round(fit_purity$loglik, 2),
    purity_cval = purity_cval,
    hisens_cval = hisens_cval,
    n_segments_purity = nrow(seg_purity),
    n_segments_hisens = nrow(seg_hisens),
    fraction_genome_altered = round(fga, 4),
    fraction_loh = round(frac_loh, 4),
    flags = flags_txt,
    stringsAsFactors = FALSE
)

write.table(summary_df, file.path(out_dir, paste0(pair_id, ".purity_ploidy_summary.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(seg_purity, file.path(out_dir, paste0(pair_id, ".facets_purity_segments.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(seg_hisens, file.path(out_dir, paste0(pair_id, ".facets_hisens_segments.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

altered_segs <- seg_hisens[seg_hisens$cn_state != "DIPLOID", , drop = FALSE]
altered_segs <- altered_segs[order(-altered_segs$length_bp), , drop = FALSE]
write.table(altered_segs, file.path(out_dir, paste0(pair_id, ".facets_altered_segments.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(
    list(xx = xx, oo_purity = oo_purity, fit_purity = fit_purity,
         oo_hisens = oo_hisens, fit_hisens = fit_hisens, summary = summary_df),
    file = file.path(out_dir, paste0(pair_id, ".facets_fits.rds"))
)

print(summary_df)

# Save genome-wide FACETS profiles (LogR, logOR, integer CN, cellular fraction)
save_dual <- function(stem, w_in, h_in, expr_fn) {
    pdf(file.path(out_dir, paste0(pair_id, ".", stem, ".pdf")), width = w_in, height = h_in)
    expr_fn()
    dev.off()
    png(file.path(out_dir, paste0(pair_id, ".", stem, ".png")), width = w_in * 200, height = h_in * 200, res = 200)
    expr_fn()
    dev.off()
}

title_pur <- sprintf("%s (Pass 1 cval=%g | purity=%.2f | ploidy=%.2f)",
                     pair_id, purity_cval, est_purity, est_ploidy)
save_dual("facets_genome_purity", 12, 8, function() {
    plotSample(x = oo_purity, emfit = fit_purity, sname = title_pur)
})

title_hi <- sprintf("%s (Pass 2 hisens cval=%g | purity=%.2f | ploidy=%.2f)",
                    pair_id, hisens_cval, est_purity, est_ploidy)
save_dual("facets_genome_hisens", 12, 8, function() {
    plotSample(x = oo_hisens, emfit = fit_hisens, sname = title_hi)
})

save_dual("facets_spider_diagnostic", 7, 7, function() {
    logRlogORspider(oo_purity$out, oo_purity$dipLogR)
    title(main = paste0(pair_id, ": LogR vs logOR fit diagnostic"), line = 2.5)
})

save_dual("facets_cn_state_summary", 9, 5.5, function() {
    state_levels <- c("HOMDEL", "HETLOSS_LOH", "CN_LOH", "DIPLOID", "GAIN", "AMP")
    state_cols <- c("#B2182B", "#EF8A62", "#FDB863", "#D9D9D9", "#67A9CF", "#2166AC")
    auto_segs <- seg_hisens[seg_hisens$chrom %in% 1:22, , drop = FALSE]
    mb_by_state <- sapply(state_levels, function(st) {
        sum(as.numeric(auto_segs$length_bp[auto_segs$cn_state == st]), na.rm = TRUE) / 1e6
    })
    par(mar = c(7.2, 5, 3.8, 1.5))
    ymax <- max(1, max(mb_by_state) * 1.15)
    bp <- barplot(mb_by_state, names.arg = state_levels, col = state_cols, border = NA,
                  ylim = c(0, ymax), las = 2, ylab = "Autosomal span (Mb)",
                  main = sprintf("Autosomal genomic span by CN state (chr1-22, FGA = %.1f%%)",
                                 100 * ifelse(is.na(fga), 0, fga)))
    text(bp, mb_by_state, labels = sprintf("%.1f", mb_by_state), pos = 3, cex = 0.85)
})
