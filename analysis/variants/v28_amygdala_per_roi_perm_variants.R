# 28: five per-ROI spec-curve variants (amygdala) showing permutation results.
# Jamie, 2026-12-03: liked v4 per ROI; "But how to show permutation info/values? Can you give
# me 5 more in this space?" Needs 24_permutation_by_roi.R outputs. Run from project root.
source("analysis/variants/vhelpers.R")
F <- "B_speccurve_amygdala_perm"; red <- "#c0392b"
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
sides <- c("Left", "Right", "Total")
ps <- rd("permutation_by_roi_summary.csv") %>% filter(region == "Amygdala") %>% mutate(side = factor(side, sides))
env <- rd("permutation_by_roi_curve.csv") %>% filter(region == "Amygdala") %>% mutate(side = factor(side, sides))
nul <- rd("permutation_by_roi_null.csv") %>% filter(region == "Amygdala") %>% mutate(side = factor(side, sides))
a <- core %>% filter(region == "Amygdala") %>% mutate(side = factor(side, sides)) %>%
  group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>%
  mutate(sig = factor(ifelse(p < .05, "p < .05", "p ≥ .05"), c("p < .05", "p ≥ .05"))) %>%
  left_join(env, by = c("side", "rank"))
stopifnot(nrow(a) == 576, !anyNA(a$mid))
ps <- ps %>% mutate(pct = 100 * n_sig_neg / n_specs,
  lab1 = sprintf("median r %s, %s\n%.0f%% p < .05", rf(median_pr), pf(p_median_pr), pct),
  lab3 = sprintf("Median r = %s\n  permutation %s\nSignificant: %d of 192\n  null 95th pct = %.0f, %s",
                 rf(median_pr), pf(p_median_pr), n_sig_neg, null_n_sig_95, pf(p_n_sig_neg)))
sc <- scale_colour_manual(values = c(`p < .05` = red, `p ≥ .05` = "grey65"), name = NULL)
hz <- function() list(geom_hline(yintercept = 0, colour = "grey45", linewidth = .35),
                      geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .35))
foot <- "Permutation: 2,000 shuffles of stress, each applied to all specifications; one-sided p."

# v1: v4 + ranked permutation envelope behind each curve
p <- ggplot(a, aes(rank)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey88") +
  geom_line(aes(y = mid), colour = "grey55", linetype = "22", linewidth = .35) + hz() +
  geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .3, alpha = .45) +
  geom_point(aes(y = partial_r, colour = sig), size = .9) +
  geom_text(data = ps, aes(x = 96, y = .19, label = lab1), size = 3, colour = "grey15", lineheight = .95) +
  sc + facet_wrap(~ side) + coord_cartesian(ylim = c(-.38, .22)) +
  labs(title = "Amygdala: one curve per ROI, against its permutation null",
       subtitle = "Grey band = middle 95% of 2,000 permuted curves at each rank; grey dashes = permuted median.",
       caption = foot, x = "Rank within ROI", y = "Partial r (95% CI)") + th(10)
vsave(p, F, 1, "null_envelope", w = 10, h = 5)

# v2: v4 + band for the null distribution of the median, observed median line
p <- ggplot(a, aes(rank, partial_r, colour = sig)) +
  geom_rect(data = ps, aes(xmin = -Inf, xmax = Inf, ymin = null_median_lo, ymax = null_median_hi), inherit.aes = FALSE, fill = "grey90") +
  hz() + geom_hline(data = ps, aes(yintercept = median_pr), colour = "grey10", linewidth = .5) +
  geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high), linewidth = .3, alpha = .45) + geom_point(size = .9) +
  geom_label(data = ps, aes(x = 4, y = median_pr, label = paste0("median ", rf(median_pr), ", ", pf(p_median_pr))),
             inherit.aes = FALSE, hjust = 0, vjust = 1.25, size = 2.9, label.size = 0, fill = "white", colour = "grey10") +
  sc + facet_wrap(~ side) + coord_cartesian(ylim = c(-.38, .2)) +
  labs(title = "Amygdala: one curve per ROI, with the null for its median",
       subtitle = "Grey band = 95% of permuted medians; black line = observed median.",
       caption = foot, x = "Rank within ROI", y = "Partial r (95% CI)") + th(10)
vsave(p, F, 2, "median_null_band", w = 10, h = 5)

# v3: v4 + a stats box in each panel (both permutation statistics)
p <- ggplot(a, aes(rank, partial_r, colour = sig)) + hz() +
  geom_ribbon(aes(ymin = pr_ci_low, ymax = pr_ci_high), fill = "grey85", colour = NA, alpha = .6) +
  geom_point(size = .9) +
  geom_label(data = ps, aes(x = 6, y = .2, label = lab3), inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.8,
             label.size = .2, fill = "white", colour = "grey10", lineheight = 1) +
  sc + facet_wrap(~ side) + coord_cartesian(ylim = c(-.38, .2)) +
  labs(title = "Amygdala: one curve per ROI, with permutation tests",
       subtitle = "Grey ribbon = 95% CI of each specification.", caption = foot,
       x = "Rank within ROI", y = "Partial r") + th(10)
vsave(p, F, 3, "stats_box", w = 10, h = 5)

# v4: curves on top; each ROI's null distribution of the median underneath
p_top <- ggplot(a, aes(rank)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey90") + hz() +
  geom_point(aes(y = partial_r, colour = sig), size = .8) + sc + facet_wrap(~ side) +
  labs(title = "A. Specification curves (grey = 95% permutation envelope)", x = "Rank within ROI", y = "Partial r") + th(10)
p_bot <- ggplot(nul, aes(median_pr)) + geom_histogram(bins = 45, fill = "grey75", colour = "white", linewidth = .15) +
  geom_vline(data = ps, aes(xintercept = median_pr), colour = "#257de0", linewidth = 1) +
  geom_text(data = ps, aes(x = median_pr, y = Inf, label = paste0("observed ", rf(median_pr), "\n", pf(p_median_pr))),
            hjust = -.06, vjust = 1.3, size = 2.9, colour = "grey15") +
  facet_wrap(~ side) + labs(title = "B. Median r: observed vs 2,000 permutations", x = "Median partial r", y = "Permutations") + th(10)
vsave(p_top / p_bot + plot_layout(heights = c(1.3, 1)) + plot_annotation(caption = foot), F, 4, "curves_plus_null_hist", w = 10, h = 7.5)

# v5: the three curves in one panel, each with its own envelope; stats in the legend
sidec <- c(Left = "#257de0", Right = "#6a4ce2", Total = "grey20")
labs5 <- setNames(sprintf("%s: median %s, %s", ps$side, rf(ps$median_pr), pf(ps$p_median_pr)), ps$side)
p <- ggplot(a, aes(rank, colour = side)) + 
  geom_ribbon(aes(ymin = lo, ymax = hi, group = side), fill = "grey55", alpha = .1, colour = NA) + hz() +
  geom_line(aes(y = partial_r), linewidth = 1) +
  scale_colour_manual(values = sidec, labels = labs5, name = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  labs(title = "Amygdala: three specification curves against their permutation nulls",
       subtitle = "Lines = observed (192 specifications each); grey = middle 95% of permuted curves (near-identical for the three ROIs).",
       caption = foot, x = "Rank within ROI", y = "Partial r") + th(10)
vsave(p, F, 5, "overlay_legend_stats", w = 8, h = 5.5)
cat("28 done\n")
