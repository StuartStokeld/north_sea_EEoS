# Figure S: weighed catch (DATRAS CatCatchWgt) vs modelled haul biomass (B_obs)
#
# Presentation only: reads the outputs of pipeline/run_h1_measured_weight_check.R
# and draws the supplementary figure. No analysis is done here.
#
# Run from the repository root:
#   Rscript figures/fig_S_measured_vs_modelled.R
#
# Input  (override with MEASURED_CHECK_DIR): outputs/h1_measured_weight_check/
#   a per-haul CSV with columns B_meas, B_obs (g) and a flag column (ok / x10 / x100)
# Output (override with FIGURE_OUT_DIR): figures/output/
#   fig_S_measured_vs_modelled.png (300 dpi) and .pdf

suppressPackageStartupMessages({
  library(ggplot2)
})

in_dir  <- Sys.getenv("MEASURED_CHECK_DIR", "outputs/h1_measured_weight_check")
out_dir <- Sys.getenv("FIGURE_OUT_DIR", "figures/output")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Find the per-haul table -------------------------------------------------
# The check script writes several CSVs; use the one that has per-haul B_meas,
# B_obs and the unit-error flag, so this script doesn't depend on its file name.
flag_candidates <- c("flag", "unit_flag", "block_flag", "label", "block_label")

find_haul_table <- function(dir) {
  files <- list.files(dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(files) == 0) stop("No CSV files in ", dir, ". Run pipeline/run_h1_measured_weight_check.R first.")
  seen <- character()
  for (f in files) {
    hdr <- names(utils::read.csv(f, nrows = 1, check.names = FALSE))
    seen <- c(seen, sprintf("  %s: %s", basename(f), paste(hdr, collapse = ", ")))
    flag_col <- intersect(flag_candidates, hdr)
    if (all(c("B_meas", "B_obs") %in% hdr) && length(flag_col) > 0) {
      return(list(path = f, flag_col = flag_col[1]))
    }
  }
  stop("No CSV in ", dir, " has columns B_meas, B_obs and a flag column (",
       paste(flag_candidates, collapse = "/"), "). Columns found:\n", paste(seen, collapse = "\n"))
}

src <- find_haul_table(in_dir)
d <- utils::read.csv(src$path, check.names = FALSE)
d$flag <- tolower(as.character(d[[src$flag_col]]))

# Complete hauls only: both weights present and positive.
d <- d[is.finite(d$B_meas) & is.finite(d$B_obs) & d$B_meas > 0 & d$B_obs > 0, ]
unknown <- setdiff(unique(d$flag), c("ok", "x10", "x100"))
if (length(unknown) > 0) stop("Unexpected flag values: ", paste(unknown, collapse = ", "))
d$ratio <- d$B_meas / d$B_obs

# ---- Labels and summary statistics (reliable hauls) --------------------------
n_by <- table(factor(d$flag, levels = c("ok", "x10", "x100")))
fmt_n <- function(x) format(x, big.mark = ",")
lev_labels <- c(
  ok   = sprintf("Reliable (n = %s)", fmt_n(n_by[["ok"]])),
  x10  = sprintf("Recorded ~10x too small (n = %s)", fmt_n(n_by[["x10"]])),
  x100 = sprintf("Recorded ~100x too small (n = %s)", fmt_n(n_by[["x100"]]))
)
d$group <- factor(lev_labels[d$flag], levels = lev_labels)

ok <- d[d$flag == "ok", ]
med_ratio <- stats::median(ok$ratio)
q_ratio   <- stats::quantile(ok$ratio, c(0.05, 0.95))
r2        <- stats::cor(log(ok$B_meas), log(ok$B_obs))^2
# Plain ASCII so the labels render in any font; r^2 via plotmath.
stat_line1 <- sprintf("Reliable hauls: median ratio %.2f [%.2f-%.2f]", med_ratio, q_ratio[1], q_ratio[2])
stat_line2 <- sprintf("r^2 == '%.2f'", r2)

# Okabe-Ito colours (colour-blind safe); reliable hauls in a neutral blue.
pal <- stats::setNames(c("#0072B2", "#E69F00", "#D55E00"), lev_labels)

# Axis labels in kg on a log scale (data are in g).
kg_breaks <- 10^seq(0, 8, by = 2)
kg_labels <- function(g) {
  vapply(g / 1000, function(kg) {
    if (is.na(kg)) return(NA_character_)
    if (kg < 1) format(kg, scientific = FALSE, drop0trailing = TRUE)
    else format(kg, big.mark = ",", scientific = FALSE, trim = TRUE)
  }, character(1))
}

base_theme <- theme_classic(base_size = 10) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        plot.tag = element_text(face = "bold"))

# ---- Panel a: weighed vs modelled, per haul ----------------------------------
# Draw flagged hauls last so the small groups sit on top.
d_plot <- d[order(d$flag == "ok", decreasing = TRUE), ]

p_a <- ggplot(d_plot, aes(x = B_obs, y = B_meas, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(size = 0.6, alpha = 0.5, stroke = 0) +
  annotate("text", x = min(d$B_obs), y = max(d$B_meas), label = stat_line1,
           hjust = 0, vjust = 1, size = 2.6) +
  annotate("text", x = min(d$B_obs), y = max(d$B_meas) / 4, label = stat_line2, parse = TRUE,
           hjust = 0, vjust = 1, size = 2.6) +
  scale_x_log10(breaks = kg_breaks, labels = kg_labels) +
  scale_y_log10(breaks = kg_breaks, labels = kg_labels) +
  scale_colour_manual(values = pal, drop = FALSE) +
  labs(x = "Modelled biomass, B_obs (kg)", y = "Weighed catch (kg)", tag = "a") +
  guides(colour = "none") +  # one shared legend, from panel b
  base_theme

# ---- Panel b: distribution of the ratio ---------------------------------------
ref <- data.frame(x = c(1, 0.1, 0.01), lab = c("1:1", "1/10", "1/100"))

p_b <- ggplot(d, aes(x = ratio, fill = group)) +
  geom_histogram(bins = 80, colour = NA) +
  geom_vline(data = ref, aes(xintercept = x), linetype = "dashed", colour = "grey40") +
  geom_text(data = ref, aes(x = x, y = Inf, label = lab), inherit.aes = FALSE,
            vjust = 1.5, hjust = -0.15, size = 2.8, colour = "grey30") +
  scale_x_log10(breaks = c(0.001, 0.01, 0.1, 1, 10),
                labels = c("0.001", "0.01", "0.1", "1", "10")) +
  scale_fill_manual(values = pal, drop = FALSE) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(x = "Weighed / modelled biomass (log scale)", y = "Hauls", tag = "b") +
  base_theme

# ---- Combine and save --------------------------------------------------------
out_png <- file.path(out_dir, "fig_S_measured_vs_modelled.png")
out_pdf <- file.path(out_dir, "fig_S_measured_vs_modelled.pdf")
width_mm <- 180; height_mm <- 95

if (requireNamespace("patchwork", quietly = TRUE)) {
  fig <- patchwork::wrap_plots(p_a, p_b, ncol = 2, guides = "collect") &
    theme(legend.position = "bottom")
  ggsave(out_png, fig, width = width_mm, height = height_mm, units = "mm", dpi = 300)
  ggsave(out_pdf, fig, width = width_mm, height = height_mm, units = "mm")
} else if (requireNamespace("gridExtra", quietly = TRUE)) {
  for (f in c(out_png, out_pdf)) {
    if (grepl("\\.png$", f)) {
      grDevices::png(f, width = width_mm, height = height_mm, units = "mm", res = 300)
    } else {
      grDevices::pdf(f, width = width_mm / 25.4, height = height_mm / 25.4)
    }
    gridExtra::grid.arrange(p_a, p_b, ncol = 2)
    grDevices::dev.off()
  }
} else {
  ggsave(file.path(out_dir, "fig_S_measured_vs_modelled_a.png"), p_a,
         width = 90, height = 95, units = "mm", dpi = 300)
  ggsave(file.path(out_dir, "fig_S_measured_vs_modelled_b.png"), p_b,
         width = 90, height = 95, units = "mm", dpi = 300)
  message("patchwork and gridExtra not installed: saved panels a and b separately.")
}

cat(sprintf("Input:  %s\n", src$path))
cat(sprintf("Hauls:  %s reliable, %s x10, %s x100\n",
            fmt_n(n_by[["ok"]]), fmt_n(n_by[["x10"]]), fmt_n(n_by[["x100"]])))
cat(sprintf("Reliable: median ratio %.3f [%.3f, %.3f], r2 = %.3f\n",
            med_ratio, q_ratio[1], q_ratio[2], r2))
cat(sprintf("Saved:  %s\n", out_dir))
