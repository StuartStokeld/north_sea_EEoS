# Shared plotmath axis and legend labels for the figure scripts in pipeline/figures/, so the figures cannot drift
# apart. Plotmath gives true subscripts and a true minus sign; the source stays ASCII.

# EEoS residual as in the Methods: |ln B_obs - ln B_pred|, with optional text before and after, e.g.
#   lab_resid("Mean EEoS deviation ")  ->  Mean EEoS deviation |ln B_obs - ln B_pred|
lab_resid <- function(prefix = "", suffix = "") {
  as.expression(bquote(.(prefix) * "|ln " * B[obs] - "ln " * B[pred] * "|" * .(suffix)))
}

# ln B_obs / ln B_pred with optional prefix (Figure 1 axes)
lab_ln_obs <- function(prefix = "") as.expression(bquote(.(prefix) * "ln " * B[obs]))
lab_ln_pred <- function(prefix = "") as.expression(bquote(.(prefix) * "ln " * B[pred]))
