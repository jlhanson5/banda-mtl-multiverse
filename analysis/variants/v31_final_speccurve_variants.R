# 31: five variations on the near-final spec-curve figure (25_figure_speccurve_perm.R), amygdala.
# Jamie, 2026-12-03: "This is nearly it... but give me 5 variations of this". Run from project root.
source("analysis/variants/vhelpers.R")
F <- "D_speccurve_amygdala_final"; red <- "#c0392b"; blue <- "#257de0"; reg <- "Amygdala"
sides <- c("Left", "Right", "Total")
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
ps  <- rd("permutation_by_roi_summary.csv") %>% filter(region == reg)
env <- rd("permutation_by_roi_curve.csv") %>% filter(region == reg)
nul <- rd("permutation_by_roi_null.csv") %>% filter(region == reg)
a <- core %>% filter(region == reg) %>% group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>%
  mutate(rank = row_number()) %>% ungroup() %>% mutate(sig = p < .05) %>%
  left_join(env, by = c("region", "side", "rank"))
stopifnot(nrow(a) == 576, !anyNA(a$mid), nrow(nul) == 6000)
lim <- range(c(a$partial_r, a$lo, a$hi, nul$median_pr)) + c(-.01, .01)
thm <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 10.5, colour = "grey25"))
sc <- scale_colour_manual(values = c(`TRUE` = red, `FALSE` = "grey60"), guide = "none")
cap <- "Permutation: stress shuffled 2,000 times, each shuffle applied to every specification; one-sided p for the median."
sub2 <- paste0("Each panel: 192 specifications ranked by partial r (red = p < .05). Grey band = middle 95% of 2,000 permuted curves.\n",
               "Blue line = observed median; beside it, the medians of the 2,000 permuted curves on the same axis. Dashed = approximate p = .05.")

curve <- function(s, ci = FALSE, permmed = FALSE, ylab = s == "Left", sub = NULL, title = paste(s, tolower(reg)), xlab = "Rank (of 192)") {
  d <- filter(a, side == s); q <- filter(ps, side == s)
  if (is.null(sub)) sub <- sprintf("median r = %s, %.0f%% p < .05", rf(q$median_pr), 100 * mean(d$sig))
  g <- ggplot(d, aes(rank)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80", alpha = .25)
  if (permmed) g <- g + geom_line(aes(y = mid), colour = "grey50", linetype = "22", linewidth = .35)
  g <- g + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
    geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .35) +
    geom_hline(yintercept = q$median_pr, colour = blue, linewidth = .7)
  if (ci) g <- g + geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .25, alpha = .3)
  g + geom_point(aes(y = partial_r, colour = sig), size = .85) + sc +
    scale_x_continuous(breaks = c(1, 96, 192)) + coord_cartesian(ylim = lim) +
    labs(title = title, subtitle = sub, x = xlab, y = if (ylab) "Partial r (stress, volume)" else NULL) + thm
}
side_hist <- function(s, tail = FALSE, sub = NULL) {
  q <- filter(ps, side == s); nn <- filter(nul, side == s) %>% mutate(tail = median_pr <= q$median_pr)
  g <- ggplot(nn, aes(y = median_pr))
  g <- if (tail) g + geom_histogram(aes(fill = tail), bins = 40, colour = "white", linewidth = .1, boundary = q$median_pr) +
    scale_fill_manual(values = c(`TRUE` = blue, `FALSE` = "grey72"), guide = "none") else
    g + geom_histogram(bins = 40, fill = "grey72", colour = "white", linewidth = .1)
  g + geom_hline(yintercept = q$median_pr, colour = blue, linewidth = .7) + coord_cartesian(ylim = lim) +
    labs(title = " ", subtitle = if (is.null(sub)) pf(q$p_median_pr) else sub, x = "Null\nmedians", y = NULL) + thm +
    theme(axis.text = element_blank(), panel.grid = element_blank(),
          plot.subtitle = element_text(size = 10.5, colour = "grey10", face = "bold"))
}
pair <- function(g1, g2) g1 + g2 + plot_layout(widths = c(4, 1))
ann <- function(sub = sub2, title = paste0(reg, ": specification curves against their permutation nulls"))
  plot_annotation(title = title, subtitle = sub, caption = cap, theme = thm)

# v1: as the current figure, but the null bars as or more extreme than the observed median are blue (the p value as area)
p <- wrap_plots(map(sides, ~ pair(curve(.x), side_hist(.x, tail = TRUE))), nrow = 1) +
  ann(sub = paste0("Each panel: 192 specifications ranked by partial r (red = p < .05). Grey band = middle 95% of 2,000 permuted curves. Dashed = approximate p = .05.\n",
                   "Blue line = observed median; beside it, the 2,000 permuted medians on the same axis. Blue bars = as or more extreme than observed (the p value)."))
vsave(p, F, 1, "shaded_tail", w = 12.5, h = 5.9)

# v2: ROIs stacked in rows, so each curve is wider
p <- wrap_plots(map(sides, ~ pair(curve(.x, ylab = TRUE, xlab = if (.x == "Total") "Rank (of 192)" else NULL), side_hist(.x, tail = TRUE))), ncol = 1) +
  ann(sub = "192 specifications per ROI ranked by partial r (red = p < .05). Grey band = middle 95% of 2,000 permuted curves.\nBlue line = observed median; right, the 2,000 permuted medians (blue bars = as or more extreme). Dashed = approximate p = .05.")
vsave(p, F, 2, "stacked_rows", w = 9, h = 11)

# v3: the null as a sideways density with its 95% interval bracketed, observed median as a point
dens <- function(s) {
  q <- filter(ps, side == s); nn <- filter(nul, side == s)
  ggplot(nn, aes(y = median_pr)) + geom_density(fill = "grey85", colour = "grey60", linewidth = .3) +
    annotate("segment", x = 0, xend = 0, y = q$null_median_lo, yend = q$null_median_hi, colour = "grey30", linewidth = 1.2) +
    geom_hline(yintercept = q$median_pr, colour = blue, linewidth = .7) +
    annotate("point", x = 0, y = q$median_pr, colour = blue, size = 3) + coord_cartesian(ylim = lim) +
    labs(title = " ", subtitle = pf(q$p_median_pr), x = "Null\nmedians", y = NULL) + thm +
    theme(axis.text = element_blank(), panel.grid = element_blank(),
          plot.subtitle = element_text(size = 10.5, colour = "grey10", face = "bold"))
}
p <- wrap_plots(map(sides, ~ pair(curve(.x), dens(.x))), nrow = 1) +
  ann(sub = sub(" Dashed", " Black bar = middle 95% of the null medians. Dashed", sub2))
vsave(p, F, 3, "density_interval", w = 12.5, h = 5.9)

# v4: each specification's 95% CI drawn faintly, and the permuted median curve dashed inside the envelope
p <- wrap_plots(map(sides, ~ pair(curve(.x, ci = TRUE, permmed = TRUE), side_hist(.x))), nrow = 1) +
  ann(sub = "Each panel: 192 specifications ranked by partial r, with 95% CIs (red = p < .05). Grey band and dashes = middle 95% and median of 2,000 permuted curves.\nBlue line = observed median; beside it, the medians of the 2,000 permuted curves on the same axis.")
vsave(p, F, 4, "spec_cis_perm_median", w = 12.5, h = 5.9)

# v5: both permutation tests in the panel text (median and number significant), shorter header
p <- wrap_plots(map(sides, function(s) {
  q <- filter(ps, side == s)
  pair(curve(s, title = s, sub = sprintf("median r = %s\n%d/192 p < .05 (count %s)", rf(q$median_pr), q$n_sig_neg, pf(q$p_n_sig_neg))),
       side_hist(s, tail = TRUE, sub = paste0("median\n", pf(q$p_median_pr))))
}), nrow = 1) +
  ann(title = "Amygdala: stress and volume across 192 specifications per ROI",
      sub = "Red = p < .05. Grey band = middle 95% of 2,000 permuted curves. Blue = observed median, with the permuted medians beside it (blue bars = as or more extreme).")
vsave(p, F, 5, "both_tests_text", w = 12.5, h = 5.9)
cat("31 done\n")
