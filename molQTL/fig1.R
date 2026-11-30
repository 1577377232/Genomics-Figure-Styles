#!/usr/bin/env Rscript
# C367 molQTL Fig. 1: unique genes with significant associations.
# Usage: Rscript fig1.R [input.tsv] [output_directory]
# Requires ggplot2 and svglite.
suppressPackageStartupMessages(library(ggplot2))
if (!requireNamespace("svglite", quietly = TRUE)) stop("Please install svglite")

PARAM <- list(
  width_mm = 165, height_mm = 102, dpi = 600,
  font_family = "sans",
  axis_text_size = 10.5,
  value_size = 3.1,
  legend_size = 10,
  bar_width = 0.18,
  value_color = "#111111",
  axis_color = "#222222",
  legend_x = 0.985,
  legend_y = 0.115,
  legend_row_gap_mm = 1.3,
  label_nudge = 130,
  x_limit_max = 13000,
  x_breaks = c(0, 5000, 10000),
  y_padding = 0.035,
  # Use TE labels only if the input subsets specifically represent TEs.
  use_te_labels = TRUE,
  output_prefix = "C367_molQTL_Fig1"
)

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1])))
} else {
  getwd()
}
input <- if (length(args) >= 1) args[1] else
  file.path(script_dir, "C367_绘图输入.tsv")
outdir <- if (length(args) >= 2) args[2] else script_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

d <- read.delim(input, stringsAsFactors = FALSE, check.names = FALSE)
classes <- c("SNP associated", "SNP in reference repeats",
             "SV associated", "SV repeat coverage >50%")
types <- c("eQTL", "sQTL", "exQTL")
stopifnot(all(c("cohort", "qtl_type", "category", "gene_count") %in% names(d)))
d <- d[d$cohort == "C367", , drop = FALSE]
stopifnot(
  nrow(d) == 12L,
  setequal(d$qtl_type, types),
  setequal(d$category, classes),
  !anyDuplicated(d[c("qtl_type", "category")]),
  all(is.finite(d$gene_count)),
  all(d$gene_count >= 0),
  all(d$gene_count == floor(d$gene_count)),
  max(d$gene_count) + PARAM$label_nudge < PARAM$x_limit_max
)

colors <- c(
  "SNP associated" = "#386C8C",
  "SNP in reference repeats" = "#A6C9D9",
  "SV associated" = "#78659C",
  "SV repeat coverage >50%" = "#C5B8D8"
)
legend_labels <- if (PARAM$use_te_labels) {
  c("SNP", "SNP in ref. TEs", "SV", "TEV")
} else {
  c("SNP", "SNP in ref. repeats", "SV", "Repeat-SV")
}
d$category <- factor(d$category, levels = classes)
d$color <- unname(colors[as.character(d$category)])
d$legend_label <- legend_labels[as.integer(d$category)]
d$y <- 4 - match(d$qtl_type, types) +
  c(0.30, 0.10, -0.10, -0.30)[as.integer(d$category)]

# Compute the complete bar extent, not only the center coordinates.
# This prevents the top SNP bar (11,463) from being dropped.
y_limits <- range(d$y) +
  c(-1, 1) * (PARAM$bar_width / 2 + PARAM$y_padding)

fmt <- function(x) {
  format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
}

p <- ggplot(d, aes(x = gene_count, y = y, fill = category)) +
  geom_col(orientation = "y", width = PARAM$bar_width, colour = NA) +
  geom_text(
    aes(label = fmt(gene_count)),
    hjust = 0, nudge_x = PARAM$label_nudge,
    size = PARAM$value_size, colour = PARAM$value_color,
    family = PARAM$font_family, fontface = "bold"
  ) +
  scale_fill_manual(values = colors, breaks = classes,
                    labels = legend_labels, drop = FALSE) +
  scale_y_continuous(breaks = c(3, 2, 1), labels = types,
                     expand = c(0, 0)) +
  scale_x_continuous(breaks = PARAM$x_breaks, labels = fmt,
                     expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, PARAM$x_limit_max),
                  ylim = y_limits, expand = FALSE) +
  labs(x = NULL, y = NULL, fill = NULL) +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE)) +
  theme_classic(base_family = PARAM$font_family, base_size = 11.5) +
  theme(
    axis.line = element_line(colour = PARAM$axis_color, linewidth = 0.55),
    axis.ticks.x = element_line(colour = PARAM$axis_color, linewidth = 0.55),
    axis.ticks.y = element_blank(),
    axis.ticks.length = grid::unit(1.5, "mm"),
    axis.text.x = element_text(
      colour = PARAM$axis_color, size = PARAM$axis_text_size,
      face = "plain", margin = margin(t = 3)
    ),
    axis.text.y = element_text(
      colour = PARAM$axis_color, size = PARAM$axis_text_size,
      face = "bold", margin = margin(r = 6)
    ),
    axis.title = element_blank(),
    legend.justification = c(1, 0),
    legend.direction = "vertical",
    legend.title = element_blank(),
    legend.text = element_text(size = PARAM$legend_size, colour = "#111111"),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.key = element_blank(),
    legend.key.width = grid::unit(4.5, "mm"),
    legend.key.height = grid::unit(3.3, "mm"),
    legend.spacing.y = grid::unit(PARAM$legend_row_gap_mm, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(4, 5, 4, 4, "mm")
  )

if (packageVersion("ggplot2") >= "3.5.0") {
  p <- p + theme(legend.position = "inside",
                 legend.position.inside = c(PARAM$legend_x, PARAM$legend_y),
                 legend.justification.inside = c(1, 0),
                 legend.key.spacing.y = grid::unit(PARAM$legend_row_gap_mm, "mm"))
} else {
  p <- p + theme(legend.position = c(PARAM$legend_x, PARAM$legend_y),
                 legend.key.height = grid::unit(4.8, "mm"))
}

stem <- file.path(outdir, PARAM$output_prefix)
ggsave(paste0(stem, ".pdf"), p, device = grDevices::cairo_pdf,
       width = PARAM$width_mm, height = PARAM$height_mm, units = "mm", bg = "white")
ggsave(paste0(stem, ".svg"), p, device = svglite::svglite,
       width = PARAM$width_mm, height = PARAM$height_mm, units = "mm", bg = "white")
ggsave(paste0(stem, ".png"), p,
       width = PARAM$width_mm, height = PARAM$height_mm, units = "mm",
       dpi = PARAM$dpi, bg = "white")
write.table(d[c("cohort", "qtl_type", "category", "gene_count", "legend_label", "color")],
            paste0(stem, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(capture.output(sessionInfo()), file.path(outdir, "R_sessionInfo.txt"))
message("Figures and data written to: ", normalizePath(outdir))
