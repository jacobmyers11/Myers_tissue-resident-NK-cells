# Figure 2A-C and Supplemental Figure 2A-B, Liang et al. GSE256395.
# This is the expression-only version of run_analysis.R. It uses base R.
# Run with Rscript run_analysis.R or source this file from the repository root.
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
root <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
out <- file.path(root, "results")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
input <- function(name) {
    read.csv(file.path(root, "data", paste0(name, ".csv.gz")),
             check.names = FALSE, stringsAsFactors = FALSE, row.names = 1)
}

# All three tables have a unique barcode in their first column.
meta <- input("cell_metadata")
panel <- input("selected_gene_expression_SCT")
fox <- input("Foxo1")
ids <- rownames(meta)
stopifnot(length(ids) == 19961L, length(unique(meta$sample)) == 3L,
          setequal(ids, rownames(panel)), setequal(ids, rownames(fox)))
main <- c("Ncr1", "Klf2")
supp <- c("Zeb2", "Tbx21", "Eomes", "Foxo1")
genes <- c(main, supp)
# These values already equal log(1 + SCT-corrected counts).
x <- as.matrix(cbind(panel[ids, setdiff(genes, "Foxo1"), drop = FALSE],
                     fox[ids, "Foxo1", drop = FALSE]))
u <- as.matrix(meta[, c("UMAP_1", "UMAP_2")])
stopifnot(identical(rownames(x), ids), identical(colnames(x), genes),
          all(is.finite(u)), all(is.finite(x)), all(x >= 0))
rm(panel, fox)

groups <- c("EILP", "sEILP2", "EOMES_pos_NK_neg", "mNK", "ILCP", "ILC2P",
            "intermediate_ILC", "ILC1", "Rorc_APC")
labels <- c("EILP", "sEILP2", "Eomes+ NK- precursor", "Mature NK", "ILCP",
            "ILC2P", "Intermediate ILC", "ILC1", "Rorc+ APC")
cols <- c("#9d9cd5", "#b0799a", "#355828", "#cd6839", "#f6b3b0",
          "#e69b00", "#6c5d9e", "#e87b89", "#abccbe")
cl <- factor(meta$annotated_clusters, levels = groups)
stopifnot(!anyNA(cl), all(table(cl) > 0))
caps <- apply(x, 2, quantile, probs = 0.99, names = FALSE)
stopifnot(all(caps > 0))
pal <- colorRampPalette(c("#ffe59a", "#f69255", "#bc477c", "#54216e"))(256)

# Retain the input UMAP. Plot low values first so high values remain visible.
atlas <- function() {
    layout(matrix(1:2, 1, 2), widths = c(1.6, 1))
    par(mar = c(3.7, 3.7, 2.5, .3), mgp = c(2.2, .65, 0), las = 1)
    plot(u, col = cols[as.integer(cl)], pch = 16, cex = .32, asp = 1,
         xlab = "UMAP1", ylab = "UMAP2", main = "Bone marrow NK/ILC atlas")
    par(mar = rep(0, 4))
    plot.new()
    legend("left", legend = labels, col = cols, pch = 16, bty = "n", y.intersp = 1.28)
}
feature <- function(g) {
    v <- x[, g]
    ord <- order(v)
    color <- rep("#dedede", length(v))
    pos <- v > 0
    color[pos] <- pal[1 + floor(pmin(v[pos] / caps[g], 1) * 255)]
    par(mar = c(.7, .4, 2.2, 2.1))
    plot(u[ord, ], pch = 16, col = color[ord], cex = .33, asp = 1, axes = FALSE,
         xlab = "", ylab = "", main = g, font.main = 3)
    usr <- par("usr")
    dx <- diff(usr[1:2])
    dy <- diff(usr[3:4])
    left <- usr[2] - .018 * dx
    y <- usr[3] + seq(.03, .37, length.out = 257) * dy
    rect(left, y[-257], left + .02 * dx, y[-1], col = pal, border = NA, xpd = NA)
    text(left + .025 * dx, y[c(1, 257)], c("0", formatC(caps[g], digits = 2, format = "g")),
         pos = 4, cex = .82, xpd = NA)
}
violin <- function(g) {
    par(mar = c(7.7, 4.3, 2.5, .6), mgp = c(2.6, .65, 0), las = 1)
    top <- max(x[, g]) * 1.1 + .1
    plot(NA, xlim = c(.4, 9.6), ylim = c(0, top), xaxt = "n", xaxs = "i",
         xlab = "", ylab = "Log1p SCT expression",
         main = bquote(bolditalic(.(g)) ~ bold("expression")))
    for (i in seq_along(groups)) {
        v <- x[cl == groups[i], g]
        if (sd(v) > 0) {
            d <- density(v, bw = .18 * sd(v), from = min(v), to = max(v), n = 256)
            w <- .4 * d$y / max(d$y)
            polygon(c(i - w, rev(i + w)), c(d$x, rev(d$x)), col = cols[i], border = NA)
        }
        q <- quantile(v, c(.25, .5, .75))
        segments(i, q[1], i, q[3], lwd = 2.1)
        points(i, q[2], pch = 21, bg = "white", cex = .65)
        text(i, top * .97, paste0("n=", length(v)), cex = .74)
    }
    axis(1, at = 1:9, labels = FALSE)
    text(1:9, par("usr")[3] - .053 * top, labels, srt = 45, adj = 1, xpd = NA, cex = .86)
}
draw <- function(name, width, height, code) {
    pdf(file.path(out, paste0(name, ".pdf")), width = width, height = height,
        useDingbats = FALSE, family = "Helvetica", pointsize = 11)
    on.exit(dev.off())
    force(code)
    invisible(NULL)
}
draw("Fig2A_atlas", 7.5, 4.7, atlas())
for (g in genes) {
    draw(paste0(if (g %in% main) "Fig2B_" else "FigS2A_", g), 4, 3.8, feature(g))
    draw(paste0(if (g %in% main) "Fig2C_" else "FigS2B_", g), 6.4, 4.9, violin(g))
}

# Share the unrounded values behind the distributions and the feature scales.
stats_by_gene <- do.call(rbind, lapply(genes, function(g) {
    do.call(rbind, lapply(groups, function(group) {
        v <- x[cl == group, g]
        q <- quantile(v, c(.25, .5, .75), names = FALSE)
        data.frame(gene = g, cluster = group, n = length(v), mean = mean(v),
                   median = q[2], q25 = q[1], q75 = q[3])
    }))
}))
write.csv(stats_by_gene, file.path(out, "violin_summaries.csv"), row.names = FALSE)
write.csv(data.frame(gene = names(caps), cap = caps),
          file.path(out, "feature_scales.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "R_session.txt"))
message("Wrote 13 plots and summary tables to ", out)
