# strain_expanded_figs.R — figure functions shared by 20_strain_expanded.R (N = 187)
# and 32_strain_expanded_imputed.R (N = 197, imputed puberty). Needs dplyr + ggplot2 + patchwork.
#   res: one row per score x ROI with label, family, metric, region, side, partial_r,
#        pr_ci_low, pr_ci_high, p, p_fdr
#   meas: the 36 scores (var, label, family, metric)

suppressPackageStartupMessages(library(patchwork))
# Jamie, 2026-12-03: "let's not worry about max T" -> "Yes, FDR only": every figure marks BH FDR
# (q < .05 across the 108 models per region) as the only correction. p_maxT stays in the CSVs.
sig_levels <- c("FDR q < .05", "p < .05 (uncorrected)", "p ≥ .05")
sig_cols <- c(`FDR q < .05` = "#c0392b", `p < .05 (uncorrected)` = "#eba29d", `p ≥ .05` = "grey70")
sig_tier <- function(p, p_fdr, ...) factor(case_when(
  p_fdr < .05 ~ sig_levels[1], p < .05 ~ sig_levels[2], TRUE ~ sig_levels[3]), sig_levels)

# Heatmap of all 216 models. Jamie, 2026-12-03: "make it a double line and a single line
# instead of the thick/er boxes" -> ruled "Double = corrected, single = p < .05":
# single box = p < .05 uncorrected only; double box = also survives FDR (max-T dropped).
# Jamie, 2026-12-03 (Figure 4): ruled "Region shades" (amygdala red, hippocampus orange, darker =
# more negative r, zero/positive grey, to match Figures 1-3), "Match title style" and "Clearer
# correction marks" (heavier double box plus bold numbers; the single/double meaning is unchanged).
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
r_max <- .3                                          # shade saturates at r = -.30
shade <- function(r, region) {
  v <- round(pmin(pmax(-r, 0), r_max) / r_max * 100) + 1
  unlist(Map(function(i, rg) colorRampPalette(c("#f2f2f2", reg_col[[rg]]))(101)[i], v, region))
}
strain_heatmap <- function(res, meas, title = "Expanded STRAIN analysis: every score x ROI",
                           sub = "Cell = partial r (age, sex, puberty, eTIV).") {
  ord <- meas %>% filter(metric == "Severity") %>% pull(label) %>% unique()
  rows <- unique(paste0(meas$label, " (", tolower(meas$metric), ")")[
    order(match(meas$family, c("Core", "Life domain", "Characteristic")), match(meas$label, ord), meas$metric)])
  hm <- res %>% mutate(
    family = factor(family, c("Core", "Life domain", "Characteristic")),
    side = factor(side, c("Left", "Right", "Total")),
    row_lab = factor(paste0(label, " (", tolower(metric), ")"), rev(rows)),
    corrected = p_fdr < .05,
    fill = shade(partial_r, region), ink = ifelse(partial_r < -.2 & region == "Amygdala", "white", "grey10"))   # white on orange is too faint
  box <- function(d, w, h, lw) geom_tile(data = d, fill = NA, colour = "grey10", linewidth = lw, width = w, height = h)
  th <- theme_minimal(base_size = 8.5) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8.5, colour = "grey30"),
          strip.text.y = element_text(angle = 0, face = "bold"),
          strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text.x = element_text(face = "bold", size = 9.5), strip.placement = "outside",
          axis.text.x.top = element_text(face = "bold"))
  g <- ggplot(hm, aes(side, row_lab)) +
    geom_tile(aes(fill = fill), colour = "white", linewidth = .6) +
    box(~ subset(.x, p < .05), .92, .84, .4) +           # outer line: every p < .05 cell
    box(~ subset(.x, corrected), .76, .58, .55) +        # inner line: survives correction
    geom_text(aes(label = sprintf("%.2f", partial_r), colour = ink,
                  fontface = ifelse(corrected, "bold", "plain")), size = 2.4) +
    facet_grid(family ~ region, scales = "free_y", space = "free_y") +
    scale_fill_identity() + scale_colour_identity() + scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, title = title,
         subtitle = paste0(sub, "\nSingle box = p < .05 (uncorrected); double box and bold = also survives FDR correction (q < .05)."),
         caption = "Corrections across 108 models per region.") + th
  # key: the two region scales, 0 to -.30
  k <- expand.grid(r = seq(0, -r_max, by = -.01), region = names(reg_col)) %>%
    mutate(fill = shade(r, as.character(region)), region = factor(region, rev(names(reg_col))))
  key <- ggplot(k, aes(r, region, fill = fill)) + geom_tile(height = .8) + scale_fill_identity() +
    scale_x_reverse(breaks = c(0, -.1, -.2, -.3), labels = c("0 or above", "-.10", "-.20", "-.30 or below"),
                    expand = c(0, 0)) +
    labs(x = "Partial r (darker = smaller volume with more stress)", y = NULL) +
    theme_minimal(base_size = 8) + theme(panel.grid = element_blank(), axis.text.y = element_text(face = "bold"))
  g / (plot_spacer() + key + plot_spacer() + plot_layout(widths = c(1, 2.2, 1))) + plot_layout(heights = c(1, .035))
}

# Ranked curve vs permutation envelope. Jamie, 2026-12-03: "Shouldn't the partial r have
# a confidence interval around them" -> each model's 95% CI drawn as a vertical line.
strain_curve <- function(res, null_curve, perm_overall,
                         title = "Expanded STRAIN analysis: ranked results vs. what chance produces") {
  cv <- res %>% group_by(region) %>% arrange(partial_r, .by_group = TRUE) %>%
    mutate(rank = row_number()) %>% ungroup() %>% mutate(sig = sig_tier(p, p_fdr))
  lab_curve <- perm_overall %>% transmute(region, lab = sprintf(
    "Observed median r = %.3f (perm p = %.3f)\n%d of 108 models p < .05 (perm p = %.3f)",
    median_pr, p_median_pr, n_sig_neg, p_n_sig_neg))
  ggplot(cv, aes(rank, partial_r)) +
    geom_ribbon(data = null_curve, aes(rank, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey88") +
    geom_line(data = null_curve, aes(rank, mid), colour = "grey55", linetype = "22", linewidth = .4) +
    geom_hline(yintercept = 0, colour = "grey45", linewidth = .3) +
    geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .3, alpha = .45) +
    geom_point(aes(colour = sig, shape = metric), size = 1.6) +
    geom_text(data = lab_curve, aes(x = 3, y = .27, label = lab), hjust = 0, vjust = 1,
              size = 2.7, lineheight = .95, colour = "grey15", inherit.aes = FALSE) +
    facet_wrap(~ region) +
    scale_colour_manual(values = sig_cols, name = NULL, drop = FALSE) +
    scale_shape_manual(values = c(Severity = 16, Count = 1), name = NULL) +
    coord_cartesian(ylim = c(-.42, .27)) +
    labs(x = "Models ranked by partial r (108 per region: 36 scores x 3 ROIs)", y = "Partial r (stress score, volume), 95% CI",
         title = title,
         subtitle = paste0("Vertical lines = 95% CI of each model: a model has p < .05 when its CI excludes 0.\n",
                           "Grey band = 95% of ranked curves from 2,000 joint permutations (dashed = median); it tests the curve as a whole, not single models.")) +
    theme_bw(base_size = 9) +
    theme(legend.position = "top", panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95"))
}

# All 216 models as a dot plot (moved from 20_strain_expanded.R so it can be redrawn from the CSVs).
strain_dotplot <- function(res, meas, title = "Expanded STRAIN analysis: 36 scores × 3 ROIs per region",
                           sub = "Covariates fixed: age, sex, puberty, eTIV. N = 187. FDR across 108 models per region.") {
  ord <- meas %>% filter(metric == "Severity") %>% pull(label) %>% unique()
  pd <- res %>% mutate(label = factor(label, rev(ord)),
    family = factor(family, c("Core", "Life domain", "Characteristic")),
    side = factor(side, c("Left", "Right", "Total")), sig = sig_tier(p, p_fdr))
  ggplot(pd, aes(partial_r, label, shape = metric)) +
    geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) +
    geom_linerange(aes(xmin = pr_ci_low, xmax = pr_ci_high, colour = sig),
                   position = position_dodge(width = .6), linewidth = .35, alpha = .6) +
    geom_point(aes(colour = sig), position = position_dodge(width = .6), size = 1.6) +
    facet_grid(family ~ region + side, scales = "free_y", space = "free_y") +
    scale_colour_manual(values = sig_cols, name = NULL, drop = FALSE) +
    scale_shape_manual(values = c(Severity = 16, Count = 1), name = NULL) +
    scale_x_continuous(breaks = c(-.2, 0, .2)) +
    labs(x = "Partial r (stress score, volume) with 95% CI", y = NULL, title = title, subtitle = sub) +
    theme_bw(base_size = 8.5) +
    theme(legend.position = "top", panel.grid.minor = element_blank(),
          strip.text.y = element_text(angle = 0), strip.background = element_rect(fill = "grey95"))
}
