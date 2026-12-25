#!/usr/bin/env Rscript
# Parse Delly and Manta PASS somatic VCFs, compute caller concordance, and export Wally/IGV BED regions.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 12) {
    stop("Usage: compare_svs.R <delly_vcf> <manta_vcf> <out_dir> <pair_id> <tumor_sm> <normal_sm> <window_bp> <min_len_bp> <top_n> <pad_bp> <max_span_bp> <fai_path>")
}

delly_vcf    <- args[1]
manta_vcf    <- args[2]
out_dir      <- args[3]
pair_id      <- args[4]
tumor_sm     <- args[5]
normal_sm    <- args[6]
window_bp    <- as.integer(args[7])
min_len_bp   <- as.integer(args[8])
top_n        <- as.integer(args[9])
pad_bp       <- as.integer(args[10])
max_span_bp  <- as.integer(args[11])
fai_path     <- args[12]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

chr_lens <- setNames(integer(0), character(0))
if (file.exists(fai_path)) {
    fai <- read.delim(fai_path, header = FALSE, stringsAsFactors = FALSE)
    chr_lens <- setNames(as.numeric(fai[[2]]), fai[[1]])
}

get_info_val <- function(info_vec, key) {
    pat <- paste0("(?:^|;)", key, "=([^;]+)")
    m <- regexpr(pat, info_vec, perl = TRUE)
    out <- rep(NA_character_, length(info_vec))
    hit <- m > 0
    if (any(hit)) {
        s <- attr(m, "capture.start")[hit, 1]
        l <- attr(m, "capture.length")[hit, 1]
        out[hit] <- substr(info_vec[hit], s, s + l - 1L)
    }
    out
}

parse_sv_vcf <- function(vcf_path, caller_name, tumor_id, normal_id, min_len) {
    empty_df <- data.frame(
        caller = character(0), sv_id = character(0), svtype = character(0),
        chrom1 = character(0), pos1 = integer(0), chrom2 = character(0), pos2 = integer(0),
        svlen = integer(0), qual = numeric(0), somatic_score = numeric(0),
        tum_pe = integer(0), tum_sr = integer(0), tum_alt = integer(0),
        norm_alt = integer(0), mate_id = character(0), stringsAsFactors = FALSE
    )
    if (!file.exists(vcf_path)) return(empty_df)

    con <- gzfile(vcf_path, open = "rt")
    lines <- readLines(con, warn = FALSE)
    close(con)

    hdr_idx <- grep("^#CHROM\t", lines)
    if (length(hdr_idx) == 0) return(empty_df)
    hdr <- strsplit(sub("^#", "", lines[hdr_idx[length(hdr_idx)]]), "\t", fixed = TRUE)[[1]]

    body <- lines[!grepl("^#", lines) & nzchar(lines)]
    if (length(body) == 0) return(empty_df)

    mat <- do.call(rbind, strsplit(body, "\t", fixed = TRUE))
    colnames(mat) <- hdr[seq_len(ncol(mat))]

    filt <- mat[, "FILTER"]
    keep_pass <- filt %in% c("PASS", ".")
    mat <- mat[keep_pass, , drop = FALSE]
    if (nrow(mat) == 0) return(empty_df)

    sample_cols <- if (ncol(mat) >= 10) colnames(mat)[10:ncol(mat)] else character(0)
    t_col <- if (tumor_id %in% sample_cols) tumor_id else if ("TUMOR" %in% toupper(sample_cols)) sample_cols[toupper(sample_cols) == "TUMOR"][1] else if (length(sample_cols) >= 1) sample_cols[1] else NA_character_
    n_col <- if (normal_id %in% sample_cols) normal_id else if (length(sample_cols) >= 2) setdiff(sample_cols, t_col)[1] else NA_character_

    info <- mat[, "INFO"]
    svtype <- get_info_val(info, "SVTYPE")
    svtype[is.na(svtype)] <- "UNK"
    svtype[svtype == "TRA"] <- "BND"

    chrom1 <- mat[, "CHROM"]
    pos1 <- as.integer(mat[, "POS"])
    end_info <- suppressWarnings(as.integer(get_info_val(info, "END")))
    chr2_info <- get_info_val(info, "CHR2")
    pos2_info <- suppressWarnings(as.integer(get_info_val(info, "POS2")))
    svlen_raw <- suppressWarnings(as.integer(get_info_val(info, "SVLEN")))
    mate_id <- get_info_val(info, "MATEID")
    somatic_score <- suppressWarnings(as.numeric(get_info_val(info, "SOMATICSCORE")))
    qual <- suppressWarnings(as.numeric(mat[, "QUAL"]))

    # Parse ALT breakend notation (e.g. N[chr3:12345[ or ]12:54321]A)
    alt <- mat[, "ALT"]
    bnd_m <- regexpr("[\\[\\]]([^:\\[\\]]+):([0-9]+)[\\[\\]]", alt, perl = TRUE)
    bnd_chr <- rep(NA_character_, nrow(mat))
    bnd_pos <- rep(NA_integer_, nrow(mat))
    hit_bnd <- bnd_m > 0
    if (any(hit_bnd)) {
        cs <- attr(bnd_m, "capture.start")[hit_bnd, , drop = FALSE]
        cl <- attr(bnd_m, "capture.length")[hit_bnd, , drop = FALSE]
        bnd_chr[hit_bnd] <- substr(alt[hit_bnd], cs[, 1], cs[, 1] + cl[, 1] - 1L)
        bnd_pos[hit_bnd] <- as.integer(substr(alt[hit_bnd], cs[, 2], cs[, 2] + cl[, 2] - 1L))
    }

    chrom2 <- ifelse(!is.na(chr2_info), chr2_info, ifelse(!is.na(bnd_chr), bnd_chr, chrom1))
    pos2 <- ifelse(!is.na(pos2_info), pos2_info,
            ifelse(!is.na(bnd_pos), bnd_pos,
            ifelse(!is.na(end_info), end_info, pos1)))

    # VCF 4.2 breakend notation: same-chromosome [p[s (5to5) or s]p] (3to3) records represent inversions (e.g. Manta)
    is_bnd_inv <- (svtype == "BND") & (chrom1 == chrom2) &
                  (grepl("^\\[[^\\[\\]]+\\[[A-Za-z]+$", alt) | grepl("^[A-Za-z]+\\][^\\[\\]]+\\]$", alt))
    svtype[is_bnd_inv] <- "INV"

    svlen <- ifelse(svtype == "BND" & chrom1 != chrom2, NA_integer_,
             ifelse(!is.na(svlen_raw), abs(svlen_raw), abs(pos2 - pos1)))

    # Extract paired-end and split-read support per sample
    extract_support <- function(col_name) {
        pe <- integer(nrow(mat))
        sr <- integer(nrow(mat))
        if (is.na(col_name)) return(list(pe = pe, sr = sr))
        fmt_list <- strsplit(mat[, "FORMAT"], ":", fixed = TRUE)
        val_list <- strsplit(mat[, col_name], ":", fixed = TRUE)
        for (i in seq_len(nrow(mat))) {
            kv <- setNames(val_list[[i]], fmt_list[[i]][seq_along(val_list[[i]])])
            if ("PR" %in% names(kv)) {
                pr <- suppressWarnings(as.integer(strsplit(kv[["PR"]], ",", fixed = TRUE)[[1]]))
                if (length(pr) >= 2 && !is.na(pr[2])) pe[i] <- pr[2]
            } else if ("DV" %in% names(kv)) {
                dv <- suppressWarnings(as.integer(kv[["DV"]]))
                if (!is.na(dv)) pe[i] <- dv
            }
            if ("SR" %in% names(kv)) {
                s <- suppressWarnings(as.integer(strsplit(kv[["SR"]], ",", fixed = TRUE)[[1]]))
                if (length(s) >= 2 && !is.na(s[2])) sr[i] <- s[2]
            } else if ("RV" %in% names(kv)) {
                rv <- suppressWarnings(as.integer(kv[["RV"]]))
                if (!is.na(rv)) sr[i] <- rv
            }
        }
        list(pe = pe, sr = sr)
    }

    t_sup <- extract_support(t_col)
    n_sup <- extract_support(n_col)

    df <- data.frame(
        caller = caller_name,
        sv_id = ifelse(mat[, "ID"] == ".", paste0(caller_name, "_", seq_len(nrow(mat))), mat[, "ID"]),
        svtype = svtype,
        chrom1 = chrom1,
        pos1 = pos1,
        chrom2 = chrom2,
        pos2 = pos2,
        svlen = svlen,
        qual = qual,
        somatic_score = somatic_score,
        tum_pe = t_sup$pe,
        tum_sr = t_sup$sr,
        tum_alt = t_sup$pe + t_sup$sr,
        norm_alt = n_sup$pe + n_sup$sr,
        mate_id = mate_id,
        stringsAsFactors = FALSE
    )

    # Canonicalize endpoint order so reciprocal BND records collapse to one event
    swap <- (df$chrom1 > df$chrom2) | (df$chrom1 == df$chrom2 & df$pos1 > df$pos2)
    if (any(swap)) {
        c1 <- df$chrom1[swap]; p1 <- df$pos1[swap]
        df$chrom1[swap] <- df$chrom2[swap]; df$pos1[swap] <- df$pos2[swap]
        df$chrom2[swap] <- c1; df$pos2[swap] <- p1
    }

    # Deduplicate Manta reciprocal MATEID BND records
    seen_ids <- character(0)
    keep_non_recip <- logical(nrow(df))
    for (i in seq_len(nrow(df))) {
        mid <- df$mate_id[i]
        if (!is.na(mid) && mid %in% seen_ids) {
            keep_non_recip[i] <- FALSE
        } else {
            keep_non_recip[i] <- TRUE
            seen_ids <- c(seen_ids, df$sv_id[i])
        }
    }
    df <- df[keep_non_recip, , drop = FALSE]

    # Enforce minimum SV size (50 bp) for intrachromosomal non-BND events
    keep_size <- df$svtype %in% c("BND", "INS") | is.na(df$svlen) | df$svlen >= min_len
    df <- df[keep_size, , drop = FALSE]
    df$mate_id <- NULL
    df
}

delly_df <- parse_sv_vcf(delly_vcf, "Delly", tumor_sm, normal_sm, min_len_bp)
manta_df <- parse_sv_vcf(manta_vcf, "Manta", tumor_sm, normal_sm, min_len_bp)

write.table(delly_df, file.path(out_dir, paste0(pair_id, ".delly_somatic_svs.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(manta_df, file.path(out_dir, paste0(pair_id, ".manta_somatic_svs.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Match Delly and Manta calls within breakpoint tolerance
matched_delly <- rep(NA_integer_, nrow(delly_df))
used_manta <- rep(FALSE, nrow(manta_df))

if (nrow(delly_df) > 0 && nrow(manta_df) > 0) {
    for (i in seq_len(nrow(delly_df))) {
        cand <- which(
            !used_manta &
            manta_df$svtype == delly_df$svtype[i] &
            manta_df$chrom1 == delly_df$chrom1[i] &
            manta_df$chrom2 == delly_df$chrom2[i] &
            abs(manta_df$pos1 - delly_df$pos1[i]) <= window_bp &
            abs(manta_df$pos2 - delly_df$pos2[i]) <= window_bp
        )
        if (length(cand) > 0) {
            dists <- abs(manta_df$pos1[cand] - delly_df$pos1[i]) + abs(manta_df$pos2[cand] - delly_df$pos2[i])
            best <- cand[which.min(dists)]
            matched_delly[i] <- best
            used_manta[best] <- TRUE
        }
    }
}

hit_idx <- which(!is.na(matched_delly))
consensus_df <- if (length(hit_idx) > 0) {
    m_idx <- matched_delly[hit_idx]
    d_sub <- delly_df[hit_idx, , drop = FALSE]
    m_sub <- manta_df[m_idx, , drop = FALSE]
    out <- data.frame(
        svtype = d_sub$svtype,
        chrom1 = m_sub$chrom1,
        pos1_manta = m_sub$pos1,
        pos1_delly = d_sub$pos1,
        chrom2 = m_sub$chrom2,
        pos2_manta = m_sub$pos2,
        pos2_delly = d_sub$pos2,
        svlen = ifelse(!is.na(m_sub$svlen), m_sub$svlen, d_sub$svlen),
        manta_id = m_sub$sv_id,
        delly_id = d_sub$sv_id,
        manta_tum_pe = m_sub$tum_pe,
        manta_tum_sr = m_sub$tum_sr,
        manta_tum_alt = m_sub$tum_alt,
        delly_tum_pe = d_sub$tum_pe,
        delly_tum_sr = d_sub$tum_sr,
        delly_tum_alt = d_sub$tum_alt,
        total_tum_alt = m_sub$tum_alt + d_sub$tum_alt,
        manta_somatic_score = m_sub$somatic_score,
        stringsAsFactors = FALSE
    )
    out[order(-out$total_tum_alt, out$chrom1, out$pos1_manta), , drop = FALSE]
} else {
    data.frame(
        svtype = character(0), chrom1 = character(0), pos1_manta = integer(0), pos1_delly = integer(0),
        chrom2 = character(0), pos2_manta = integer(0), pos2_delly = integer(0), svlen = integer(0),
        manta_id = character(0), delly_id = character(0), manta_tum_pe = integer(0), manta_tum_sr = integer(0),
        manta_tum_alt = integer(0), delly_tum_pe = integer(0), delly_tum_sr = integer(0),
        delly_tum_alt = integer(0), total_tum_alt = integer(0), manta_somatic_score = numeric(0),
        stringsAsFactors = FALSE
    )
}

write.table(consensus_df, file.path(out_dir, paste0(pair_id, ".consensus_somatic_svs.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

all_types <- sort(unique(c("DEL", "DUP", "INV", "BND", "INS", delly_df$svtype, manta_df$svtype)))
summary_df <- do.call(rbind, lapply(all_types, function(st) {
    d_n <- sum(delly_df$svtype == st)
    m_n <- sum(manta_df$svtype == st)
    c_n <- sum(consensus_df$svtype == st)
    data.frame(
        svtype = st,
        delly_pass = d_n,
        manta_pass = m_n,
        consensus = c_n,
        delly_only = max(0L, d_n - c_n),
        manta_only = max(0L, m_n - c_n),
        stringsAsFactors = FALSE
    )
}))
summary_df <- rbind(summary_df, data.frame(
    svtype = "TOTAL",
    delly_pass = nrow(delly_df),
    manta_pass = nrow(manta_df),
    consensus = nrow(consensus_df),
    delly_only = max(0L, nrow(delly_df) - nrow(consensus_df)),
    manta_only = max(0L, nrow(manta_df) - nrow(consensus_df)),
    stringsAsFactors = FALSE
))

write.table(summary_df, file.path(out_dir, paste0(pair_id, ".sv_summary_by_type.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(summary_df)

# Build prioritized candidate table (consensus SVs first, followed by highest-support single-caller SVs)
cand_rows <- list()
if (nrow(consensus_df) > 0) {
    cand_rows[[length(cand_rows) + 1L]] <- data.frame(
        source = "Consensus",
        svtype = consensus_df$svtype,
        chrom1 = consensus_df$chrom1,
        pos1 = consensus_df$pos1_manta,
        chrom2 = consensus_df$chrom2,
        pos2 = consensus_df$pos2_manta,
        svlen = consensus_df$svlen,
        support = consensus_df$total_tum_alt,
        norm_alt = integer(nrow(consensus_df)),
        stringsAsFactors = FALSE
    )
}
m_unmatched <- manta_df[!used_manta, , drop = FALSE]
if (nrow(m_unmatched) > 0) {
    cand_rows[[length(cand_rows) + 1L]] <- data.frame(
        source = "Manta_only",
        svtype = m_unmatched$svtype,
        chrom1 = m_unmatched$chrom1,
        pos1 = m_unmatched$pos1,
        chrom2 = m_unmatched$chrom2,
        pos2 = m_unmatched$pos2,
        svlen = m_unmatched$svlen,
        support = m_unmatched$tum_alt,
        norm_alt = m_unmatched$norm_alt,
        stringsAsFactors = FALSE
    )
}
d_unmatched <- delly_df[is.na(matched_delly), , drop = FALSE]
if (nrow(d_unmatched) > 0) {
    cand_rows[[length(cand_rows) + 1L]] <- data.frame(
        source = "Delly_only",
        svtype = d_unmatched$svtype,
        chrom1 = d_unmatched$chrom1,
        pos1 = d_unmatched$pos1,
        chrom2 = d_unmatched$chrom2,
        pos2 = d_unmatched$pos2,
        svlen = d_unmatched$svlen,
        support = d_unmatched$tum_alt,
        norm_alt = d_unmatched$norm_alt,
        stringsAsFactors = FALSE
    )
}

cand_df <- if (length(cand_rows) > 0) do.call(rbind, cand_rows) else data.frame()
if (nrow(cand_df) > 0) {
    # Prioritize Consensus first, then clean somatic calls (0 normal alt reads), then highest tumor read support
    prio <- ifelse(cand_df$source == "Consensus", 1L, ifelse(cand_df$norm_alt == 0L, 2L, 3L))
    cand_df <- cand_df[order(prio, -cand_df$support), , drop = FALSE]
    top_df <- head(cand_df, top_n)

    clamp_coord <- function(chr, start_pos, end_pos) {
        s <- max(1L, as.integer(start_pos))
        e <- max(s + 1L, as.integer(end_pos))
        if (chr %in% names(chr_lens)) {
            max_l <- as.integer(chr_lens[[chr]])
            e <- min(e, max_l)
            s <- min(s, max(1L, e - 1L))
        }
        c(s, e)
    }

    wally_lines <- list()
    igv_lines <- list()
    for (k in seq_len(nrow(top_df))) {
        r <- top_df[k, ]
        tag_base <- sprintf("rank%02d_%s_%s", k, r$source, r$svtype)
        same_chr <- (r$chrom1 == r$chrom2)
        span <- if (same_chr) abs(r$pos2 - r$pos1) else Inf

        if (same_chr && span <= max_span_bp) {
            coords <- clamp_coord(r$chrom1, min(r$pos1, r$pos2) - pad_bp, max(r$pos1, r$pos2) + pad_bp)
            lbl <- sprintf("%s_%s_%d_%d", tag_base, gsub("[^A-Za-z0-9]", "", r$chrom1), r$pos1, r$pos2)
            wally_lines[[length(wally_lines) + 1L]] <- data.frame(
                chrom = r$chrom1, start = coords[1], end = coords[2], name = lbl, stringsAsFactors = FALSE
            )
            igv_lines[[length(igv_lines) + 1L]] <- wally_lines[[length(wally_lines)]]
        } else {
            c1 <- clamp_coord(r$chrom1, r$pos1 - pad_bp, r$pos1 + pad_bp)
            c2 <- clamp_coord(r$chrom2, r$pos2 - pad_bp, r$pos2 + pad_bp)
            lbl1 <- sprintf("%s_bp1_%s_%d", tag_base, gsub("[^A-Za-z0-9]", "", r$chrom1), r$pos1)
            lbl2 <- sprintf("%s_bp2_%s_%d", tag_base, gsub("[^A-Za-z0-9]", "", r$chrom2), r$pos2)
            wally_lines[[length(wally_lines) + 1L]] <- data.frame(
                chrom = r$chrom1, start = c1[1], end = c1[2], name = lbl1, stringsAsFactors = FALSE
            )
            wally_lines[[length(wally_lines) + 1L]] <- data.frame(
                chrom = r$chrom2, start = c2[1], end = c2[2], name = lbl2, stringsAsFactors = FALSE
            )
            igv_lines[[length(igv_lines) + 1L]] <- wally_lines[[length(wally_lines) - 1L]]
            igv_lines[[length(igv_lines) + 1L]] <- wally_lines[[length(wally_lines)]]
        }
    }

    wally_bed <- do.call(rbind, wally_lines)
    igv_bed <- do.call(rbind, igv_lines)
    write.table(wally_bed, file.path(out_dir, paste0(pair_id, ".wally_regions.bed")),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    write.table(igv_bed, file.path(out_dir, paste0(pair_id, ".igv_regions.bed")),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

# Plot caller comparison & SV size distribution
draw_comparison_plots <- function() {
    sub_sum <- summary_df[summary_df$svtype != "TOTAL", , drop = FALSE]
    par(mfrow = c(1, 2), mar = c(5, 4.5, 3.5, 1.5))

    mat_counts <- rbind(
        DELLY = sub_sum$delly_pass,
        Manta = sub_sum$manta_pass,
        Consensus = sub_sum$consensus
    )
    colnames(mat_counts) <- sub_sum$svtype
    cols <- c("#2B6CB0", "#D95F02", "#1B9E77")
    ymax <- max(1, max(mat_counts) * 1.25)
    barplot(mat_counts, beside = TRUE, col = cols, border = NA, ylim = c(0, ymax),
            ylab = "PASS somatic SV count", xlab = "Normalized SV class",
            main = "A. Normalized PASS somatic SVs by class")
    legend("topright", legend = rownames(mat_counts), fill = cols, bty = "n", cex = 0.9)

    lens_d <- delly_df$svlen[!is.na(delly_df$svlen) & delly_df$svlen > 0]
    lens_m <- manta_df$svlen[!is.na(manta_df$svlen) & manta_df$svlen > 0]
    if (length(lens_d) > 0 || length(lens_m) > 0) {
        all_l <- log10(c(lens_d, lens_m))
        brks <- seq(floor(min(all_l)), ceiling(max(all_l)), length.out = 20)
        if (length(lens_m) > 0) {
            hist(log10(lens_m), breaks = brks, col = rgb(0.85, 0.37, 0.01, 0.45), border = "white",
                 xlab = "log10(SV length in bp)", ylab = "Count",
                 main = "B. Intrachromosomal SV size distribution")
            if (length(lens_d) > 0) {
                hist(log10(lens_d), breaks = brks, col = rgb(0.17, 0.42, 0.69, 0.45), border = "white", add = TRUE)
            }
        } else {
            hist(log10(lens_d), breaks = brks, col = rgb(0.17, 0.42, 0.69, 0.55), border = "white",
                 xlab = "log10(SV length in bp)", ylab = "Count",
                 main = "B. Intrachromosomal SV size distribution")
        }
        legend("topright", legend = c("Manta", "DELLY"),
               fill = c(rgb(0.85, 0.37, 0.01, 0.55), rgb(0.17, 0.42, 0.69, 0.55)), bty = "n", cex = 0.9)
    } else {
        plot.new()
        title(main = "No intrachromosomal SV lengths to plot")
    }
}

pdf(file.path(out_dir, paste0(pair_id, ".sv_caller_comparison.pdf")), width = 11, height = 5)
draw_comparison_plots()
dev.off()

png(file.path(out_dir, paste0(pair_id, ".sv_caller_comparison.png")), width = 2200, height = 1000, res = 200)
draw_comparison_plots()
dev.off()
