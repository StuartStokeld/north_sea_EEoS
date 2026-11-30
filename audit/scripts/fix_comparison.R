# Compare saved pipeline runs (one outputs/ snapshot per column): haul and rectangle counts, H1 metrics,
# and the primary CAR H2/H3 phase slopes with Bonferroni p (x4 within each hypothesis family).
#
# Usage (from the repo root):
#   Rscript audit/scripts/fix_comparison.R out_prefix label1=dir1 label2=dir2 ...
# Each dir is a copy of outputs/ holding haul_eeos_predictions.rds and phase_v2_reporting_model_objects.rds.
# Writes <out_prefix>_h1.csv, <out_prefix>_car.csv and <out_prefix>.md (tables only).

suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly = TRUE)
out_prefix <- args[1]
runs <- args[-1]
labels <- sub("=.*", "", runs)
dirs <- sub("^[^=]*=", "", runs)

h1_metrics <- function(p) {
  y <- log(p$B_obs)
  x <- log(p$B_pred)
  r <- y - x
  ss_tot <- sum((y - mean(y))^2)
  tibble(
    h1_hauls = nrow(p),
    log_r2_1to1 = 1 - sum(r^2) / ss_tot,
    pearson_r = cor(y, x),
    mean_log_bias = mean(r),
    bias_removed_r2 = 1 - sum((r - mean(r))^2) / ss_tot,
    median_Bpred_over_Bobs = median(p$B_pred / p$B_obs)
  )
}

h1 <- list()
car <- list()
for (i in seq_along(dirs)) {
  d <- dirs[i]
  p <- readRDS(file.path(d, "haul_eeos_predictions.rds"))
  m <- h1_metrics(p)
  rep_path <- file.path(d, "phase_v2_reporting_model_objects.rds")
  if (file.exists(rep_path)) {
    rep <- readRDS(rep_path)
    dat <- rep$data
    resp <- all.vars(rep$formula_car_v2)[1]
    m$h2h3_hauls <- nrow(dat)
    m$h2h3_rectangles <- length(unique(as.character(dat$stat_rec)))
    m$car_response <- resp
    car[[i]] <- as.data.frame(rep$slopes) %>%
      filter(model_id == "wb_car_v2") %>%
      transmute(run = labels[i], response = resp, component, phase, slope = fp_slope, se = fp_slope_se,
                raw_p = 2 * pnorm(-abs(fp_slope / fp_slope_se)), bonferroni_p = pmin(1, 4 * raw_p))
  }
  h1[[i]] <- bind_cols(tibble(run = labels[i]), m)
}
h1 <- bind_rows(h1)
car <- bind_rows(car)
readr::write_csv(h1, paste0(out_prefix, "_h1.csv"))
readr::write_csv(car, paste0(out_prefix, "_car.csv"))

fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
stars <- function(raw, bonf) ifelse(bonf < 0.05, "**", ifelse(raw < 0.05, "*", ""))
h1_rows <- list(
  "H1 hauls" = format(h1$h1_hauls, big.mark = ","),
  "H2/H3 hauls" = format(h1$h2h3_hauls, big.mark = ","),
  "H2/H3 rectangles" = as.character(h1$h2h3_rectangles),
  "1:1 log R²" = fmt(h1$log_r2_1to1, 4),
  "Pearson r (ln B_obs, ln B_pred)" = fmt(h1$pearson_r, 4),
  "Mean log bias (ln B_obs − ln B_pred)" = fmt(h1$mean_log_bias, 3),
  "Bias-removed R²" = fmt(h1$bias_removed_r2, 4),
  "Median B_pred / B_obs" = fmt(h1$median_Bpred_over_Bobs, 3),
  "H2/H3 response" = paste0("`", h1$car_response, "`")
)
md <- c(paste0("| | ", paste(labels, collapse = " | "), " |"),
        paste0("|---|", paste(rep("---", length(labels)), collapse = "|"), "|"))
for (nm in names(h1_rows)) md <- c(md, paste0("| ", nm, " | ", paste(h1_rows[[nm]], collapse = " | "), " |"))
md <- c(md, "", paste0("| Term | Phase | ", paste(labels, collapse = " | "), " |"),
        paste0("|---|---|", paste(rep("---", length(labels)), collapse = "|"), "|"))
cells <- car %>% mutate(cell = sprintf("%+.4f (%.4f) p_bonf %s%s", slope, se,
                                       formatC(bonferroni_p, format = "g", digits = 2), stars(raw_p, bonferroni_p)))
for (cp in unique(paste(cells$component, cells$phase))) {
  sub <- cells[paste(cells$component, cells$phase) == cp, ]
  v <- sub$cell[match(labels, sub$run)]
  v[is.na(v)] <- "—"
  md <- c(md, paste0("| ", sub("FP_between", "H2 FP_between", sub("FP_within", "H3 FP_within", strsplit(cp, " ")[[1]][1])),
                     " | ", strsplit(cp, " ")[[1]][2], " | ", paste(v, collapse = " | "), " |"))
}
md <- c(md, "", "Cells: slope (SE) and Bonferroni p (×4 per family). `*` raw p < 0.05; `**` Bonferroni p < 0.05.")
writeLines(md, paste0(out_prefix, ".md"))
cat(md, sep = "\n")
