options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript plot_heatmaps.R GENE_TPM_CSV SAMPLE_METADATA_TSV OUTPUT_DIR")
}
expr_file <- args[1]
meta_file <- args[2]
work <- args[3]
if (!file.exists(expr_file)) stop("TPM matrix not found: ", expr_file)
if (!file.exists(meta_file)) stop("Sample metadata not found: ", meta_file)
dir.create(work, recursive = TRUE, showWarnings = FALSE)

dataset_order <- c(
  "TG_DEV_MICROSPORE", "TG_DEV_MEGASPORE", "TG_DEV_FRUIT",
  "TG_TISSUE_PANEL", "TG_PHENO_YELLOW_GREEN", "TG_TREAT_ETHYLENE",
  "TG_TREAT_N_GR24", "TG_STRESS_DROUGHT", "TG_COMP_TAXACEAE"
)
dataset_titles <- c(
  "Microspore / pollen", "Megaspore development", "Seed kernel development",
  "Tissue panel", "Yellow / green leaves", "Aril development (DASP)",
  "Nitrogen / GR24", "Drought", "Comparative-study samples"
)
names(dataset_titles) <- dataset_order

tpm <- read.csv(expr_file, row.names = 1, check.names = FALSE)
meta <- read.delim(meta_file, check.names = FALSE)
rownames(meta) <- meta$expression_column
meta <- meta[colnames(tpm), , drop = FALSE]
stopifnot(nrow(tpm) == 46762L, ncol(tpm) == 114L)
stopifnot(!anyNA(meta$dataset_id), identical(rownames(meta), colnames(tpm)))

condition_label <- function(x) {
  x <- as.character(x)
  x[x == "User-confirmed replicate group"] <- "Replicate group"
  x
}

study <- vector("list", length(dataset_order))
names(study) <- dataset_order
all_offdiag <- numeric()
for (k in dataset_order) {
  samples <- rownames(meta)[meta$dataset_id == k]
  sub <- as.matrix(tpm[, samples, drop = FALSE])
  keep <- rowSums(sub >= 1) >= 2
  corr <- cor(log2(sub[keep, , drop = FALSE] + 1), method = "pearson")
  dmat <- 1 - corr
  dmat[dmat < 0] <- 0
  hc <- hclust(as.dist(dmat), method = "average")
  conditions <- condition_label(meta[samples, "Condition"])
  names(conditions) <- samples
  study[[k]] <- list(samples = samples, genes = sum(keep), corr = corr,
                     hc = hc, conditions = conditions)
  all_offdiag <- c(all_offdiag, corr[lower.tri(corr)])
}

scale_min <- floor(min(all_offdiag) * 20) / 20
scale_max <- 1
# ColorBrewer YlGnBu, matching the original heatmap family.
heat_cols <- colorRampPalette(c(
  "#FFFFD9", "#EDF8B1", "#C7E9B4", "#7FCDBB",
  "#41B6C4", "#1D91C0", "#225EA8", "#0C2C84"
))(256)
condition_cols <- c(
  "#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE",
  "#AA3377", "#BBBBBB", "#000000", "#EE7733", "#33BBEE",
  "#009988", "#CC3311", "#0077BB", "#EE3377", "#BBBB00",
  "#44AA99", "#AA4499", "#DDCC77", "#117733", "#332288"
)

draw_legend <- function(levels, cols) {
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
  n <- length(levels)
  text(0.06, 0.95, "Pearson r", adj = c(0, 0.5), cex = 0.78)
  text(0.40, 0.95, "Condition", adj = c(0, 0.5), cex = 0.78)
  for (i in seq_len(n)) {
    y <- 0.87 - (i - 1) * 0.065
    rect(0.40, y - 0.014, 0.48, y + 0.014, col = cols[i], border = NA)
    text(0.52, y, levels[i], adj = c(0, 0.5), cex = if (n > 7) 0.67 else 0.74)
  }
  x0 <- 0.07; x1 <- 0.16; y0 <- 0.285; y1 <- 0.87
  for (i in seq_along(heat_cols)) {
    ya <- y0 + (i - 1) / length(heat_cols) * (y1 - y0)
    yb <- y0 + i / length(heat_cols) * (y1 - y0)
    rect(x0, ya, x1, yb, col = heat_cols[i], border = NA)
  }
  rect(x0, y0, x1, y1, border = "#59636D", lwd = 0.6)
  text(0.20, y0, sprintf("%.2f", scale_min), adj = c(0, 0.5), cex = 0.68)
  text(0.20, y1, "1.00", adj = c(0, 0.5), cex = 0.68)
}

draw_heatmap <- function(info, title, outfile, type = c("png", "pdf", "svg")) {
  type <- match.arg(type)
  n <- length(info$samples)
  size <- if (n >= 25) 14 else if (n >= 18) 12 else if (n >= 10) 9 else 7.5
  width <- size * 1.38
  if (type == "png") png(outfile, width = width, height = size, units = "in", res = 400, bg = "white")
  if (type == "pdf") pdf(outfile, width = width, height = size, useDingbats = FALSE)
  if (type == "svg") svg(outfile, width = width, height = size)
  on.exit(dev.off(), add = TRUE)

  layout(matrix(c(1, 2, 3, 3), nrow = 2), widths = c(5.6, 1.9), heights = c(1.25, 6.25))
  par(family = "sans")
  ord <- info$hc$order
  corr <- info$corr[ord, ord, drop = FALSE]
  samples <- colnames(corr)
  cond <- info$conditions[samples]
  levels <- unique(cond)
  cols <- setNames(condition_cols[seq_along(levels)], levels)
  tissue_names <- c(
    gen = "Root",
    jing = "Stem",
    ye = "Leaf",
    qingpi = "Aril",
    qingguo = "Young seed",
    zhongren = "Seed kernel",
    zhongke = "Seed coat"
  )
  if (identical(unname(title), "Tissue panel")) {
    stopifnot(all(samples %in% names(tissue_names)))
    display_samples <- unname(tissue_names[samples])
    y_labels <- display_samples
  } else {
    display_samples <- samples
    y_labels <- paste0(samples, " | ", cond)
  }
  left_mar <- max(7.4, min(13.5, 0.34 * max(nchar(y_labels))))
  bottom_mar <- max(8.2, min(13.5, 0.30 * max(nchar(display_samples))))

  par(mar = c(0.2, left_mar, 3.2, 1.2))
  plot(as.dendrogram(info$hc), leaflab = "none", axes = FALSE, xaxs = "i", yaxs = "i")
  title(main = sprintf("%s: sample correlations and hierarchical clustering (n=%d)", title, n),
        cex.main = 1.05, line = 1.0)

  par(mar = c(bottom_mar, left_mar, 0.3, 1.2))
  plot.new()
  plot.window(xlim = c(0.5, n + 0.5), ylim = c(0.5, n + 1.35), xaxs = "i", yaxs = "i")
  clipped <- corr
  clipped[clipped < scale_min] <- scale_min
  clipped[clipped > scale_max] <- scale_max
  idx <- round((clipped - scale_min) / (scale_max - scale_min) * 255) + 1
  for (i in seq_len(n)) for (j in seq_len(n)) {
    y <- n - i + 1
    rect(j - 0.5, y - 0.5, j + 0.5, y + 0.5, col = heat_cols[idx[i, j]], border = NA)
  }
  abline(h = seq(0.5, n + 0.5, 1), v = seq(0.5, n + 0.5, 1),
         col = adjustcolor("white", alpha.f = 0.22), lwd = 0.25)
  for (j in seq_len(n)) {
    rect(j - 0.5, n + 0.68, j + 0.5, n + 1.18, col = cols[cond[j]], border = NA)
  }
  cex_lab <- if (n >= 25) 0.48 else if (n >= 18) 0.56 else if (n >= 10) 0.64 else 0.74
  axis(1, at = seq_len(n), labels = display_samples, las = 2, tick = FALSE, line = -0.2, cex.axis = cex_lab)
  axis(2, at = seq_len(n), labels = rev(y_labels), las = 2,
       tick = FALSE, line = -0.35, cex.axis = cex_lab)
  box(col = "#59636D", lwd = 0.55)

  par(mar = c(1.5, 0.5, 3.2, 1.0))
  draw_legend(levels, cols[levels])
  dev.off()
  on.exit(NULL, add = FALSE)
}

stats <- list()
for (i in seq_along(dataset_order)) {
  k <- dataset_order[i]
  prefix <- sprintf("%02d_geneTPM_clustered_correlation_heatmap_%s", 51 + i, k)
  for (ext in c("png", "pdf", "svg")) {
    draw_heatmap(study[[k]], dataset_titles[k], file.path(work, paste0(prefix, ".", ext)), ext)
  }
  x <- study[[k]]$corr
  off <- x[lower.tri(x)]
  stats[[i]] <- data.frame(dataset_id = k, dataset = dataset_titles[k], n_samples = ncol(x),
                           genes_used = study[[k]]$genes, min_r = min(off),
                           median_r = median(off), max_r = max(off),
                           shared_scale_min = scale_min, shared_scale_max = scale_max)
  message("Saved ", prefix)
}
write.table(do.call(rbind, stats), file.path(work, "00_geneTPM_clustered_heatmap_statistics.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
