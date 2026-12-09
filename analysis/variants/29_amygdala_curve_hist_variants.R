# 29: five more variants in the style of B v4 (per-ROI curves + permutation null histograms), amygdala.
# Jamie, 2026-12-03: picked B v4 ("I like 4 of 5"), then "Give me 5 more like that". Run from project root.
source("analysis/variants/vhelpers.R"); suppressPackageStartupMessages(library(forcats))
F <- "C_speccurve_amygdala_hist"; red <- "#c0392b"; blue <- "#257de0"
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
sides <- c("Left", "Right", "Total")
ps <- rd("permutation_by_roi_summary.csv") %>% filter(region == "Amygdala") %>% mutate(side = factor(side, sides))
env <- rd("permutation_by_roi_curve.csv") %>% filter(region == "Amygdala") %>% mutate(side = factor(side, sides))
nul <- rd("permutation_by_roi_null.csv") %>% filter(region == "Amygdala") %>% mutate(side = factor(side, sides)) %>%
  left_join(ps %>% select(side, obs_m = median_pr, obs_n = n_sig_neg), by = "side") %>%
  mutate(tail_m = median_pr <= obs_m, tail_n = n_sig_neg >= obs_n)
a <- core %>% filter(region == "Amygdala") %>% mutate(side = factor(side, sides)) %>%
  group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>%
  mutate(sig = factor(ifelse(p < .05, "p < .05", "p ≥ .05"), c("p < .05", "p ≥ .05"))) %>%
  left_join(env, by = c("side", "rank"))
stopifnot(nrow(a) == 576, !anyNA(a$mid), nrow(nul) == 6000)
sc <- scale_colour_manual(values = c(`p < .05` = red, `p ≥ .05` = "grey65"), name = NULL)
hz <- function() list(geom_hline(yintercept = 0, colour = "grey45", linewidth = .35),
                      geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .35))
foot <- "Permutation: 2,000 shuffles of stress, each applied to all specifications; one-sided p."
curves <- function(ci = FALSE, title = "A. Specification curves (grey = 95% permutation envelope)") {
  g <- ggplot(a, aes(rank)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey90") + hz()
  if (ci) g <- g + geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .25, alpha = .4)
  g + geom_point(aes(y = partial_r, colour = sig), size = .8) + sc + facet_wrap(~ side) +
    labs(title = title, x = "Rank within ROI", y = "Partial r") + th(10)
}
obs_lab <- function(stat, pcol, fmt) geom_text(data = ps, aes(x = .data[[stat]], y = Inf,
  label = paste0("observed ", fmt(.data[[stat]]), "\n", pf(.data[[pcol]]))), hjust = -.06, vjust = 1.3, size = 2.9, colour = "grey15", inherit.aes = FALSE)

# v1: v4 with CIs; null histogram tail at/below the observed median shaded
h1 <- ggplot(nul, aes(median_pr, fill = tail_m)) + geom_histogram(bins = 45, colour = "white", linewidth = .15, boundary = 0) +
  geom_vline(data = ps, aes(xintercept = median_pr), colour = blue, linewidth = 1) + obs_lab("median_pr", "p_median_pr", rf) +
  scale_fill_manual(values = c(`TRUE` = blue, `FALSE` = "grey78"), guide = "none") + facet_wrap(~ side) +
  labs(title = "B. Median r: observed vs 2,000 permutations (blue bars = as or more extreme)", x = "Median partial r", y = "Permutations") + th(10)
vsave(curves(ci = TRUE) / h1 + plot_layout(heights = c(1.3, 1)) + plot_annotation(caption = foot), F, 1, "ci_shaded_tail", w = 10, h = 7.5)

# v2: null for the NUMBER of significant specifications instead of the median
h2 <- ggplot(nul, aes(n_sig_neg)) + geom_histogram(binwidth = 4, boundary = 0, fill = "grey75", colour = "white", linewidth = .15) +
  geom_vline(data = ps, aes(xintercept = n_sig_neg), colour = red, linewidth = 1) +
  geom_text(data = ps, aes(x = n_sig_neg, y = Inf, label = paste0("observed ", n_sig_neg, " of 192\n", pf(p_n_sig_neg))),
            hjust = ifelse(ps$n_sig_neg > 120, 1.06, -.06), vjust = 1.3, size = 2.9, colour = "grey15") +
  scale_y_sqrt() + facet_wrap(~ side) +
  labs(title = "B. Specifications with p < .05: observed vs 2,000 permutations", x = "Number of significant specifications (of 192)", y = "Permutations (square-root scale)") + th(10)
vsave(curves() / h2 + plot_layout(heights = c(1.3, 1)) + plot_annotation(caption = foot), F, 2, "count_null", w = 10, h = 7.5)

# v3: three rows: curves, null of the median, null of the count
h3a <- h1 + labs(title = "B. Median r vs its null") + theme(plot.title = element_text(size = 10))
h3b <- h2 + labs(title = "C. Number significant vs its null", y = "Perms (sqrt)") + theme(plot.title = element_text(size = 10))
vsave(curves(title = "A. Specification curves (grey = 95% permutation envelope)") / h3a / h3b + plot_layout(heights = c(1.3, .9, .9)) +
      plot_annotation(caption = foot), F, 3, "both_tests", w = 10, h = 9.5)

# v4: curves + one compact panel of null medians as horizontal densities, observed as points
p4b <- ggplot(nul, aes(median_pr, fct_rev(side))) +
  geom_violin(fill = "grey85", colour = NA, scale = "width", width = .75) +
  geom_point(data = ps, aes(median_pr, side), colour = blue, size = 3.2) +
  geom_text(data = ps, aes(median_pr, side, label = paste0(rf(median_pr), ", ", pf(p_median_pr))), nudge_y = .32, size = 3, colour = "grey15") +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) +
  labs(title = "B. Observed median r (blue) against each ROI's null (grey)", x = "Median partial r", y = NULL) + th(10)
vsave(curves() / p4b + plot_layout(heights = c(1.4, .8)) + plot_annotation(caption = foot), F, 4, "null_violins", w = 10, h = 7)

# v5: each curve with its null drawn sideways on the same r axis
lim <- range(c(a$partial_r, a$hi, a$lo, nul$median_pr))
cols <- map(sides, function(s) {
  d <- a %>% filter(side == s); q <- ps %>% filter(side == s); nn <- nul %>% filter(side == s)
  g1 <- ggplot(d, aes(rank)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey90") + hz() +
    geom_hline(yintercept = q$median_pr, colour = blue, linewidth = .6) +
    geom_point(aes(y = partial_r, colour = sig), size = .8) + sc + coord_cartesian(ylim = lim) +
    labs(title = s, x = "Rank", y = if (s == "Left") "Partial r" else NULL) + th(12) + theme(legend.position = "none")
  g2 <- ggplot(nn, aes(y = median_pr)) + geom_histogram(bins = 40, fill = "grey75", colour = "white", linewidth = .1) +
    geom_hline(yintercept = q$median_pr, colour = blue, linewidth = .6) +
    annotate("text", x = Inf, y = q$median_pr, label = pf(q$p_median_pr), hjust = 1.05, vjust = 1.5, size = 2.8, colour = "grey15") +
    coord_cartesian(ylim = lim) + labs(title = " ", x = "Null\nmedians", y = NULL) + th(11) +
    theme(axis.text = element_blank(), panel.grid = element_blank())
  g1 + g2 + plot_layout(widths = c(4, 1))
})
vsave(wrap_plots(cols, nrow = 1) + plot_annotation(title = "Amygdala: specification curves with their permutation nulls",
      subtitle = "Blue line = observed median; right of each curve, the medians of 2,000 permuted curves on the same scale. Red = p < .05.",
      caption = foot, theme = th(12)), F, 5, "sideways_null", w = 12, h = 5.5)
cat("29 done\n")
