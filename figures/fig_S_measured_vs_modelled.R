# Figure S: weighed catch (DATRAS CatCatchWgt) vs modelled haul biomass (B_obs)
#
# Presentation only: reads the outputs of pipeline/run_h1_measured_weight_check.R
# and draws the supplementary figure. No analysis is done here.
#
# Run from the repository root:
#   Rscript figures/fig_S_measured_vs_modelled.R
#
# Plots only reliable hauls; country-years flagged x10 / x100 are excluded.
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

# ---- Reliable hauls only ------------------------------------------------------
# Country-years recorded ~10x or ~100x too small (flag x10 / x100; documented
# reporting errors, ICES 2022, 2023) are excluded and reported in the Methods.
n_flagged <- sum(d$flag != "ok")
d <- d[d$flag == "ok", ]

med_ratio <- stats::median(d$ratio)
q_ratio   <- stats::quantile(d$ratio, c(0.05, 0.95))
r2        <- stats::cor(log(d$B_meas), log(d$B_obs))^2
fmt_n <- function(x) format(x, big.mark = ",")

# Plain ASCII so the labels render in any font; r^2 via plotmath.
stat_line1 <- sprintf("n = %s hauls", fmt_n(nrow(d)))
stat_line2 <- sprintf("Median ratio %.2f [%.2f-%.2f]", med_ratio, q_ratio[1], q_ratio[2])
stat_line3 <- sprintf("r^2 == '%.2f'", r2)

col_pts <- "#0072B2"

# Axis labels in kg on a log scale (data are in g).
kg_breaks <- 10^seq(0, 8, by = 1)
kg_labels <- function(g) {
  vapply(g / 1000, function(kg) {
    if (is.na(kg)) return(NA_character_)
    if (kg < 1) format(kg, scientific = FALSE, drop0trailing = TRUE)
    else format(kg, big.mark = ",", scientific = FALSE, trim = TRUE)
  }, character(1))
}

base_theme <- theme_classic(base_size = 10) +
  theme(plot.tag = element_text(face = "bold"))

# ---- Panel a: weighed vs modelled, per haul ----------------------------------
x0 <- min(d$B_obs); y0 <- max(d$B_meas)
p_a <- ggplot(d, aes(x = B_obs, y = B_meas)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(size = 0.6, alpha = 0.4, stroke = 0, colour = col_pts) +
  annotate("text", x = x0, y = y0,        label = stat_line1, hjust = 0, vjust = 1, size = 2.6) +
  annotate("text", x = x0, y = y0 / 2.5,  label = stat_line2, hjust = 0, vjust = 1, size = 2.6) +
  annotate("text", x = x0, y = y0 / 6.25, label = stat_line3, hjust = 0, vjust = 1, size = 2.6,
           parse = TRUE) +
  scale_x_log10(breaks = kg_breaks, labels = kg_labels) +
  scale_y_log10(breaks = kg_breaks, labels = kg_labels) +
  labs(x = "Modelled biomass, B_obs (kg)", y = "Weighed catch (kg)", tag = "a") +
  base_theme

# ---- Panel b: distribution of the ratio ---------------------------------------
p_b <- ggplot(d, aes(x = ratio)) +
  geom_histogram(bins = 50, fill = col_pts, colour = NA) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_x_log10(breaks = c(0.25, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 4),
                labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE)) +
  labs(x = "Weighed / modelled biomass (log scale)", y = "Hauls", tag = "b") +
  base_theme

# ---- Combine and save --------------------------------------------------------
out_png <- file.path(out_dir, "fig_S_measured_vs_modelled.png")
out_pdf <- file.path(out_dir, "fig_S_measured_vs_modelled.pdf")
width_mm <- 180; height_mm <- 85

if (requireNamespace("patchwork", quietly = TRUE)) {
  fig <- patchwork::wrap_plots(p_a, p_b, ncol = 2)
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

cat(sprintf("Input:    %s\n", src$path))
cat(sprintf("Plotted:  %s reliable hauls (%s in x10/x100 blocks excluded)\n",
            fmt_n(nrow(d)), fmt_n(n_flagged)))
cat(sprintf("Reliable: median ratio %.3f [%.3f, %.3f], r2 = %.3f\n",
            med_ratio, q_ratio[1], q_ratio[2], r2))
cat(sprintf("Saved:    %s\n", out_dir))
