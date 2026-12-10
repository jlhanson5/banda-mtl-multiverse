# 33_figures_1_2.R — owner of main-text Figures 1 (amygdala) and 2 (hippocampus). Replaces the main-figure block of 30.
# Jamie, 2026-12-03: "I don't see how things don't overlap. Anyway to produce 10 variations of figures where a reader
# won't think the spec curve estimates are overlapping with the permutations" -> "The 1st one is promising" (side by
# side) -> "for the amydgala, 7, but with bottom element that shows the specifications of a model" -> "Yes, both".
# Design (design variants 54, version 11): per ROI, the observed curve | what 2,000 shuffles of stress give at each rank (same
# y-axis) | the 2,000 shuffled medians; the model-choice tiles under each observed curve. Observed and null never share
# a panel. Needs 01 (core results) and 27 (per-ROI permutation outputs). Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(ggplot2); library(patchwork) })
source("analysis/helpers/paths.R"); rd <- function(f) read.csv(out_path(f))
acc_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230"); sides <- c("Left", "Right", "Total")
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
core <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary)
dfr <- median(core$df_resid); r_crit <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
th <- theme_minimal(base_size = 11.5) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 10, colour = "grey25"))
ng <- "grey55"
xs <- scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1))
tile_rows <- c("No head-size adjustment", "eTIV (covariate)", "Proportion of eTIV", "Residual on eTIV", "Brain volume (covariate)",
               "Grey matter (covariate)", "+ CAT12 quality", "+ Race", "+ Parental education", "+ Diagnostic group", "Stress winsorized")

# dat / pfx / title_sfx / cap let 56 draw the same figure for the imputed N = 197 multiverse (S13-S14).
fig12 <- function(reg, dat = core, pfx = "permutation_by_roi", title_sfx = "",
                  cap = "Permutation: stress shuffled 2,000 times, each shuffle applied to every specification; one-sided p for the median.") {
  acc <- acc_col[[reg]]
  env <- rd(paste0(pfx, "_curve.csv")) %>% filter(region == reg)
  ps  <- rd(paste0(pfx, "_summary.csv")) %>% filter(region == reg)
  nul <- rd(paste0(pfx, "_null.csv")) %>% filter(region == reg)
  a <- dat %>% filter(region == reg) %>% group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>%
    mutate(rank = row_number()) %>% ungroup() %>% mutate(sig = p < .05) %>% left_join(env, by = c("region", "side", "rank"))
  stopifnot(nrow(a) == 576, !anyNA(a$mid), nrow(ps) == 3, nrow(nul) == 6000)
  lim <- range(c(a$pr_ci_low, a$pr_ci_high, a$lo, a$hi, nul$median_pr)) + c(-.01, .01)
  pans <- map(sides, function(s) {
    d <- filter(a, side == s); q <- filter(ps, side == s); nn <- filter(nul, side == s); first <- s == "Left"
    obsline <- geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed")
    g1 <- ggplot(d, aes(rank)) +
      geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .25, alpha = .3) +
      geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
      geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "dotted", linewidth = .45) + obsline +
      geom_point(aes(y = partial_r, colour = sig), size = .85) +
      scale_colour_manual(values = c(`TRUE` = acc, `FALSE` = "grey70"), guide = "none") + xs + coord_cartesian(ylim = lim) +
      labs(title = paste(s, tolower(reg)), subtitle = sprintf("median r = %s, %.0f%% p < .05", rf(q$median_pr), 100 * mean(d$sig)),
           x = NULL, y = if (first) "Partial r (stress, volume)" else NULL) + th + theme(axis.text.x = element_blank())
    g2 <- ggplot(d, aes(rank)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
      geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") + geom_line(aes(y = mid), colour = ng, linewidth = .5) + obsline +
      xs + coord_cartesian(ylim = lim) + labs(title = "Shuffled stress", subtitle = pf(q$p_median_pr), x = "Rank (of 192)", y = NULL) + th +
      theme(axis.text.y = element_blank(), plot.subtitle = element_text(face = "bold", colour = "grey10"))
    g3 <- ggplot(mutate(nn, tail = median_pr <= q$median_pr), aes(y = median_pr, fill = tail)) +
      geom_histogram(bins = 40, colour = "white", linewidth = .1, boundary = q$median_pr) + obsline +
      scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey72"), guide = "none") + coord_cartesian(ylim = lim) +
      labs(title = " ", subtitle = " ", x = "Null\nmedians", y = NULL) + th +
      theme(axis.text = element_blank(), panel.grid = element_blank(), axis.title.x = element_text(size = 9))
    tl <- d %>% transmute(rank, sig,
      `No head-size adjustment` = head == "none", `eTIV (covariate)` = head == "eTIV_cov", `Proportion of eTIV` = head == "proportion",
      `Residual on eTIV` = head == "residual", `Brain volume (covariate)` = head == "BrainSegVol_cov", `Grey matter (covariate)` = head == "TotalGrayVol_cov",
      `+ CAT12 quality` = cat12, `+ Race` = race, `+ Parental education` = parent_educ, `+ Diagnostic group` = clinical, `Stress winsorized` = transform == "winsor95") %>%
      tidyr::pivot_longer(-c(rank, sig), names_to = "row", values_to = "on") %>% filter(on) %>% mutate(row = factor(row, rev(tile_rows)))
    stopifnot(all(count(filter(tl, as.integer(row) > 5), rank)$n == 1))   # exactly one head-size option per specification
    g4 <- ggplot(tl, aes(rank, row, fill = sig)) + geom_tile(height = .75, width = 1) + geom_hline(yintercept = 5.5, colour = "grey55", linewidth = .3) +
      scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey70"), guide = "none") + xs + scale_y_discrete(drop = FALSE) +
      labs(x = "Rank (of 192)", y = NULL) + th + theme(panel.grid = element_blank(), axis.text.y = if (first) element_text(size = 8) else element_blank())
    list(top = list(g1, g2, g3), bot = list(g4, plot_spacer(), plot_spacer()))
  })
  wrap_plots(c(unlist(map(pans, "top"), recursive = FALSE), unlist(map(pans, "bot"), recursive = FALSE)),
             ncol = 9, widths = rep(c(3, 1.6, .7), 3), heights = c(2.4, 1.25)) +
    plot_annotation(title = paste0(reg, ": specification curves and their permutation nulls", title_sfx),
      subtitle = paste0("Each ROI: the 192 observed specifications (left) and what 2,000 shuffles of stress give when ranked the same way (right), on the same y-axis.\n",
                        "Far right: the 2,000 shuffled medians; coloured = as or more negative than observed (the p value). Dashed = observed median.\n",
                        "Below each curve: the choices in each specification, one column per specification in the same order (coloured = p < .05)."),
      caption = cap, theme = th)
}

if (sys.nframe() == 0) {   # run directly: draw main Figures 1-2 (sourcing, as 56 does, draws nothing)
for (reg in c("Amygdala", "Hippocampus")) {
  f <- out_path(paste0("figure_speccurve_perm_", tolower(reg), ".png"))
  ggsave(f, fig12(reg), width = 13.5, height = 8.9, dpi = 300, bg = "white"); cat("Wrote", f, "\n")
}
file.copy(out_path("figure_speccurve_perm_amygdala.png"), out_path("figure1_speccurve_amygdala.png"), overwrite = TRUE)
file.copy(out_path("figure_speccurve_perm_hippocampus.png"), out_path("figure2_speccurve_hippocampus.png"), overwrite = TRUE)
cat("Main text: Figure 1 = amygdala, Figure 2 = hippocampus\n")
}
