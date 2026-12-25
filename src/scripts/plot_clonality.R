#!/usr/bin/env Rscript
# Compute VAF-to-CCF transformations, summarize PyClone-VI clusters (or EM fallback), and render clonality figures.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) {
    stop("Usage: plot_clonality.R <mutations_with_cn.tsv> <pyclone_results.tsv> <facets_summary.tsv> <out_dir> <pair_id> <seed>")
}

mut_tsv     <- args[1]
pyclone_tsv <- args[2]
summary_tsv <- args[3]
out_dir     <- args[4]
pair_id     <- args[5]
seed        <- as.integer(args[6])

set.seed(seed)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

mut <- read.delim(mut_tsv, stringsAsFactors = FALSE)
fac <- read.delim(summary_tsv, stringsAsFactors = FALSE)
purity <- as.numeric(mut$purity[1])

# Maximum-likelihood mutant allele multiplicity m in {1..major_cn} and analytical CCF
# CCF = (VAF / p) * ((p * CN_t + 2 * (1 - p)) / m)
calc_multiplicity_and_ccf <- function(alt, dp, tcn, major_cn, p) {
    n <- length(alt)
    best_m <- integer(n)
    ccf_raw <- numeric(n)
    for (i in seq_len(n)) {
        m_grid <- seq_len(max(1L, major_cn[i]))
        denom <- p * tcn[i] + 2 * (1 - p)
        exp_vaf_clonal <- pmin(0.999, pmax(0.001, (p * m_grid) / denom))
        ll <- dbinom(alt[i], size = dp[i], prob = exp_vaf_clonal, log = TRUE)
        # Prefer m yielding CCF <= 1.25 when subclonal, otherwise best clonal likelihood
        vaf_i <- alt[i] / dp[i]
        ccf_grid <- (vaf_i / p) * (denom / m_grid)
        plausible <- which(ccf_grid <= 1.25)
        if (length(plausible) > 0) {
            m_hat <- m_grid[min(plausible)]
            if (length(plausible) > 1 && max(ll[plausible]) > ll[min(plausible)] + 2.0) {
                m_hat <- m_grid[plausible[which.max(ll[plausible])]]
            }
        } else {
            m_hat <- m_grid[which.max(ll)]
        }
        best_m[i] <- m_hat
        ccf_raw[i] <- (vaf_i / p) * (denom / m_hat)
    }
    list(multiplicity = best_m, ccf_raw = ccf_raw, ccf_capped = pmin(1.0, pmax(0.0, ccf_raw)))
}

mc <- calc_multiplicity_and_ccf(mut$alt_counts, mut$depth, mut$tcn, mut$major_cn, purity)
mut$multiplicity <- mc$multiplicity
mut$ccf_analytical <- round(mc$ccf_raw, 4)
mut$ccf_capped <- round(mc$ccf_capped, 4)

# Merge PyClone-VI clusters if available; otherwise fit a 1D Gaussian EM mixture over CCF with BIC selection
if (file.exists(pyclone_tsv)) {
    pyc <- read.delim(pyclone_tsv, stringsAsFactors = FALSE)
    pyc <- pyc[, intersect(c("mutation_id", "cluster_id", "cellular_prevalence",
                             "cellular_prevalence_std", "cluster_assignment_prob"), colnames(pyc)), drop = FALSE]
    merged <- merge(mut, pyc, by = "mutation_id", all.x = TRUE)
    method_used <- "PyClone-VI"
} else {
    fit_em_1d <- function(x, k, max_iter = 200, tol = 1e-6) {
        qs <- quantile(x, probs = seq(0.15, 0.85, length.out = k))
        mu <- as.numeric(qs)
        if (k == 1) mu <- mean(x)
        sd_vec <- rep(max(0.05, sd(x) / k), k)
        pi_vec <- rep(1 / k, k)
        n <- length(x)
        prev_ll <- -Inf

        for (it in seq_len(max_iter)) {
            dens <- sapply(seq_len(k), function(j) pi_vec[j] * dnorm(x, mean = mu[j], sd = sd_vec[j]))
            if (k == 1) dens <- matrix(dens, ncol = 1)
            row_sum <- pmax(1e-300, rowSums(dens))
            ll <- sum(log(row_sum))
            if (abs(ll - prev_ll) < tol) break
            prev_ll <- ll
            resp <- dens / row_sum
            nk <- pmax(1e-6, colSums(resp))
            pi_vec <- nk / n
            mu <- colSums(resp * x) / nk
            for (j in seq_len(k)) {
                sd_vec[j] <- max(0.03, sqrt(sum(resp[, j] * (x - mu[j])^2) / nk[j]))
            }
        }
        p_params <- 3 * k - 1
        bic <- -2 * prev_ll + p_params * log(n)
        cl <- max.col(resp, ties.method = "first")
        prob <- apply(resp, 1, max)
        list(k = k, bic = bic, cluster = cl, mu = mu[cl], sd = sd_vec[cl], prob = prob)
    }

    x_ccf <- mut$ccf_capped
    max_k <- min(5L, max(1L, floor(nrow(mut) / 15L)))
    fits <- lapply(seq_len(max_k), function(k) fit_em_1d(x_ccf, k))
    best_fit <- fits[[which.min(sapply(fits, `[[`, "bic"))]]

    merged <- mut
    merged$cluster_id <- best_fit$cluster
    merged$cellular_prevalence <- round(best_fit$mu, 4)
    merged$cellular_prevalence_std <- round(best_fit$sd, 4)
    merged$cluster_assignment_prob <- round(best_fit$prob, 4)
    method_used <- "CCF_EM_Fallback"
}

# Re-order cluster IDs descending by mean cellular prevalence (Cluster 1 = clonal trunk)
cl_means <- tapply(merged$cellular_prevalence, merged$cluster_id, mean, na.rm = TRUE)
ord_old <- names(sort(cl_means, decreasing = TRUE))
id_map <- setNames(seq_along(ord_old), ord_old)
merged$cluster_id <- as.integer(unname(id_map[as.character(merged$cluster_id)]))

merged$cn_category <- ifelse(merged$tcn == 2 & merged$minor_cn == 1, "2/1 (Diploid)",
                      ifelse(merged$tcn == 2 & merged$minor_cn == 0, "2/0 (CN-LOH)",
                      ifelse(merged$tcn == 1, "1/0 (Loss/LOH)",
                      ifelse(merged$tcn >= 3, paste0(merged$tcn, "/", merged$minor_cn, " (Gain+)"),
                             merged$cn_genotype))))

n_total_clusters <- length(unique(merged$cluster_id))
cluster_summary <- do.call(rbind, lapply(sort(unique(merged$cluster_id)), function(cid) {
    sub <- merged[merged$cluster_id == cid, , drop = FALSE]
    mean_cp <- mean(sub$cellular_prevalence, na.rm = TRUE)
    g_chr <- as.character(sub$gene)
    genes <- unique(g_chr[!is.na(g_chr) & g_chr != "." & nzchar(g_chr)])
    top_genes <- if (length(genes) > 0) paste(head(genes, 8), collapse = ",") else "."
    role_lbl <- if (n_total_clusters == 1L) {
        "Clonal_Trunk"
    } else if (cid == 1L && mean_cp >= 0.70) {
        "Clonal_Trunk"
    } else if (mean_cp >= 0.85) {
        "Clonal_Trunk"
    } else {
        "Subclone"
    }
    data.frame(
        cluster_id = cid,
        method = method_used,
        n_mutations = nrow(sub),
        fraction_mutations = round(nrow(sub) / nrow(merged), 4),
        mean_cellular_prevalence = round(mean_cp, 4),
        median_ccf_analytical = round(median(sub$ccf_capped, na.rm = TRUE), 4),
        median_raw_vaf = round(median(sub$vaf, na.rm = TRUE), 4),
        role = role_lbl,
        example_genes = top_genes,
        stringsAsFactors = FALSE
    )
}))

# Evaluate pigeonhole principle for subclonal branching under Cluster 1 trunk
subclones <- cluster_summary[cluster_summary$role == "Subclone", , drop = FALSE]
trunk_cp <- if (any(cluster_summary$role == "Clonal_Trunk")) max(cluster_summary$mean_cellular_prevalence[cluster_summary$role == "Clonal_Trunk"]) else 1.0
subclone_sum <- sum(subclones$mean_cellular_prevalence)
tree_topology <- if (n_total_clusters == 1L || nrow(subclones) == 0L) {
    "Monoclonal (single dominant clonal population)"
} else if (nrow(subclones) == 1L) {
    "Linear (Trunk -> Subclone 2)"
} else if (subclone_sum > trunk_cp + 0.05) {
    "Linear / nested hierarchy required by Pigeonhole Principle (sum of subclone CCFs > trunk CCF)"
} else {
    "Branching or linear compatible under Pigeonhole Principle (sum of subclone CCFs <= trunk CCF)"
}
cluster_summary$phylogeny_note <- tree_topology

merged <- merged[order(merged$cluster_id, -merged$cellular_prevalence, merged$chrom, merged$pos), , drop = FALSE]

write.table(merged, file.path(out_dir, paste0(pair_id, ".clonality_mutations_ccf.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cluster_summary, file.path(out_dir, paste0(pair_id, ".clonality_clusters_summary.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

print(cluster_summary)

# 3-panel clonality figure (Panel A: Raw VAF by CN state; Panel B: VAF vs unclamped CCF; Panel C: unclamped CCF density)
draw_clonality_figure <- function() {
    par(mfrow = c(1, 3), mar = c(7.2, 4.8, 3.8, 1.5))
    palette_cl <- c("#1B365D", "#008080", "#E06D53", "#8E44AD", "#D4AC0D", "#2E86C1", "#7F8C8D")
    ccf_xmax <- 2.0

    # Panel A: Raw VAF distribution across CN states
    cn_groups <- ifelse(merged$tcn == 2 & merged$minor_cn == 1, "Diploid (2/1)",
                 ifelse(merged$tcn == 2 & merged$minor_cn == 0, "CN-LOH (2/0)",
                 ifelse(merged$tcn == 1, "Loss (1/0)", "Gain (3+)")))
    cn_factor <- factor(cn_groups, levels = intersect(c("Diploid (2/1)", "CN-LOH (2/0)", "Loss (1/0)", "Gain (3+)"), unique(cn_groups)))
    boxplot(merged$vaf ~ cn_factor, col = c("#AEC6CF", "#FFD1A4", "#F4A6A6", "#B5EAD7")[seq_along(levels(cn_factor))],
            ylim = c(0, 1), ylab = "Raw Variant Allele Frequency (VAF)", xlab = "",
            las = 2, main = sprintf("A. Raw VAF by CN state (p = %.2f)", purity))
    abline(h = purity / 2, lty = 2, col = "grey30")

    # Panel B: VAF-to-CCF transformation on shared unclamped [0, 2.0] CCF scale
    cl_cols <- palette_cl[((merged$cluster_id - 1L) %% length(palette_cl)) + 1L]
    plot(merged$ccf_analytical, merged$vaf, pch = 19, cex = 0.75, col = adjustcolor(cl_cols, alpha.f = 0.65),
         xlim = c(0, ccf_xmax), ylim = c(0, 0.65),
         xlab = "Analytical Cancer Cell Fraction (CCF)", ylab = "Raw VAF",
         main = "B. VAF-to-CCF transformation (unclamped)")
    abline(v = 1.0, lty = 2, col = "grey50")
    legend("topleft",
           legend = sprintf("C%d (%s, n=%d, CP=%.2f)",
                            cluster_summary$cluster_id, cluster_summary$role,
                            cluster_summary$n_mutations, cluster_summary$mean_cellular_prevalence),
           col = palette_cl[((cluster_summary$cluster_id - 1L) %% length(palette_cl)) + 1L],
           pch = 19, bty = "n", cex = 0.85)

    # Panel C: Unclamped CCF histogram and KDE on identical [0, 2.0] scale
    x_raw <- merged$ccf_analytical
    brks <- seq(0, max(ccf_xmax, ceiling(max(x_raw) * 10) / 10), by = 0.08)
    h_obj <- hist(x_raw, breaks = brks, plot = FALSE)
    d_all <- if (nrow(merged) >= 5) density(x_raw, from = 0, to = ccf_xmax, bw = "nrd0") else NULL
    ymax_c <- max(h_obj$density, if (!is.null(d_all)) d_all$y else 0, 1) * 1.15
    plot(h_obj, freq = FALSE, col = "grey88", border = "white",
         xlim = c(0, ccf_xmax), ylim = c(0, ymax_c),
         xlab = "Analytical Cancer Cell Fraction (CCF)", ylab = "Density",
         main = sprintf("C. Subclonal CCF density (%s)", method_used))
    if (!is.null(d_all)) {
        lines(d_all, lwd = 2, col = "grey20")
    }
    abline(v = 1.0, lwd = 1.2, lty = 3, col = "grey50")
    for (i in seq_len(nrow(cluster_summary))) {
        cp <- cluster_summary$mean_cellular_prevalence[i]
        ccol <- palette_cl[((cluster_summary$cluster_id[i] - 1L) %% length(palette_cl)) + 1L]
        abline(v = cp, lwd = 2.5, lty = 2, col = ccol)
    }
}

pdf(file.path(out_dir, paste0(pair_id, ".clonality_overview.pdf")), width = 14, height = 5)
draw_clonality_figure()
dev.off()

png(file.path(out_dir, paste0(pair_id, ".clonality_overview.png")), width = 2800, height = 1000, res = 200)
draw_clonality_figure()
dev.off()
