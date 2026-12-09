# 25a: variants of 02 summary figure and 03/04 specification curves.
source("analysis/variants/vhelpers.R")
e <- new.env(); sys.source("analysis/17_summary_figure.R", envir = e)   # reuse its data
pa <- e$pa_dat; med <- e$med; nul <- e$null; perm <- e$perm; pB <- e$pB_dat

# ---------------- 02 summary figure ------------------------------------------------------
F <- "02_summary_figure"
# v1: distribution per ROI (violin) + median + permutation band
p <- ggplot(pa, aes(partial_r, side, fill = region)) +
  geom_rect(data = nul, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey92") +
  refl() +
  geom_violin(colour = NA, alpha = .8, scale = "width", width = .8) +
  geom_point(data = med, aes(m, side), inherit.aes = FALSE, shape = 21, fill = "white", size = 2.6) +
  geom_text(data = med, aes(m, side, label = sprintf("%.2f  %.0f%% sig.", m, pct)), inherit.aes = FALSE,
            nudge_y = .42, size = 2.8, colour = "grey15") +
  facet_wrap(~ region) + scale_fill_manual(values = col, guide = "none") +
  labs(title = "Stress and volume across 576 specifications per region",
       subtitle = "Violin = all specifications for that ROI; circle = median. Grey band = 95% permutation null for the median; dashed = p = .05.",
       x = "Partial r (stress, volume)", y = NULL) + th()
vsave(p, F, 1, "violins", h = 4.5)
# v2: panel B only, as a forest with value labels
p <- ggplot(pB, aes(m, check, colour = region)) +
  refl() +
  geom_line(aes(group = check), colour = "grey80", linewidth = .6) + geom_point(size = 2.6) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_manual(values = col, name = NULL) +
  labs(title = "Median partial r under alternative choices and checks", subtitle = "Dashed = approximate p = .05 for one model.",
       x = "Median partial r", y = NULL) +
  th() + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8))
vsave(p, F, 2, "checks_forest", h = 6.5)
# v3: checks as a heatmap (rows = checks, cols = region)
p <- ggplot(pB, aes(region, check, fill = m)) + geom_tile(colour = "white", linewidth = .8) +
  geom_text(aes(label = sprintf("%.3f", m)), size = 3, colour = "grey10") +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient(low = "#1a4f8f", high = "#eef3fb", name = "Median r") +
  scale_x_discrete(position = "top") +
  labs(title = "Median partial r under each check", x = NULL, y = NULL) +
  th() + theme(panel.grid = element_blank(), strip.placement = "outside",
               strip.text.y.left = element_text(angle = 0, size = 8), legend.position = "right")
vsave(p, F, 3, "checks_heatmap", w = 7, h = 6.5)
# v4: histograms of all 576 r per region, with per-ROI colouring
p <- ggplot(pa, aes(partial_r, fill = side)) +
  geom_rect(data = nul, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey92") +
  geom_histogram(binwidth = .01, colour = "white", linewidth = .2) +
  refl() +
  facet_wrap(~ region, ncol = 1) +
  scale_fill_manual(values = c(Left = "#2b2b2b", Right = "#8f8f8f", Total = "#cfcfcf"), name = "ROI") +
  labs(title = "Distribution of partial r across specifications", subtitle = "Stacked by ROI. Grey band = 95% permutation null for the median; dashed = p = .05.",
       x = "Partial r (stress, volume)", y = "Specifications") + th()
vsave(p, F, 4, "histograms", h = 5.5)
# v5: one-row "scorecard": primary median + every check as ticks on one axis per region
p <- ggplot(pB, aes(m, region)) +
  refl() +
  geom_point(aes(shape = group == "Primary", size = group == "Primary", colour = region), alpha = .85) +
  scale_shape_manual(values = c(`FALSE` = 124, `TRUE` = 16), labels = c("Check", "Primary"), name = NULL) +
  scale_size_manual(values = c(`FALSE` = 5, `TRUE` = 4), guide = "none") +
  scale_colour_manual(values = col, guide = "none") +
  labs(title = "Every check lands on the same side of zero",
       subtitle = sprintf("Each tick = median partial r under one check (%d checks); dot = primary analysis.", n_distinct(pB$check) - 1),
       x = "Median partial r", y = NULL) + th() + theme(axis.text.y = element_text(face = "bold", size = 11))
vsave(p, F, 5, "scorecard", h = 2.8)

# ---------------- 03/04 specification curves ---------------------------------------------
head_lab <- c(none = "None", eTIV_cov = "eTIV cov.", proportion = "eTIV prop.", residual = "eTIV resid.",
              BrainSegVol_cov = "Brain vol.", TotalGrayVol_cov = "Grey matter")
ind_of <- function(d) d %>% transmute(rank, ROI = side, `Head size` = head_lab[head],
  CAT12 = ifelse(cat12, "In", "Out"), Race = ifelse(race, "In", "Out"), `Parent educ.` = ifelse(parent_educ, "In", "Out"),
  `Diag. group` = ifelse(clinical, "In", "Out"), Stress = ifelse(transform == "raw", "Raw", "Winsor."), significant) %>%
  pivot_longer(-c(rank, significant), names_to = "fork", values_to = "choice") %>%
  mutate(fork = factor(fork, c("ROI", "Head size", "Diag. group", "Stress", "Parent educ.", "CAT12", "Race")))
for (reg in c("Amygdala", "Hippocampus")) {
  F <- if (reg == "Amygdala") "03_speccurve_amygdala" else "04_speccurve_hippocampus"
  d <- core %>% filter(region == reg) %>% arrange(partial_r) %>% mutate(rank = row_number(),
        sig = ifelse(p < .05, "p < .05", "p ≥ .05"))
  ttl <- sprintf("%s: %d specifications (N = 187)", reg, nrow(d))
  ind <- ind_of(d)
  tiles <- function(fill_sig = FALSE) ggplot(ind, aes(rank, choice)) +
    geom_tile(aes(fill = if (fill_sig) ifelse(significant, "p < .05", "p ≥ .05") else "x"), height = .8) +
    facet_grid(fork ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_manual(values = c(sigcol, x = "#2b2b2b"), guide = "none") +
    scale_x_continuous(breaks = NULL, expand = c(0, 0)) + labs(x = "Specifications ranked by partial r", y = NULL) +
    theme_minimal(base_size = 8.5) + theme(panel.grid = element_blank(), strip.placement = "outside",
      strip.text.y.left = element_text(angle = 0, face = "bold"), panel.spacing.y = unit(.15, "lines"))
  top <- function(...) ggplot(d, aes(rank, partial_r)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .3) +
    scale_x_continuous(breaks = NULL, expand = c(0, 0)) + th() + theme(panel.grid.major.x = element_blank())
  # v1: CI ribbon + points, dark tiles
  p1 <- top() + geom_ribbon(aes(ymin = pr_ci_low, ymax = pr_ci_high), fill = "grey88") +
    geom_point(aes(colour = sig), size = .8) + scale_colour_manual(values = sigcol, name = NULL) +
    labs(title = ttl, subtitle = "Band = 95% CI of each specification.", x = NULL, y = "Partial r")
  vsave(p1 / tiles() + plot_layout(heights = c(1.6, 2)), F, 1, "ribbon", h = 8)
  # v2: tiles coloured by significance (Simonsohn style)
  p2 <- top() + geom_point(aes(colour = sig), size = .8) + scale_colour_manual(values = sigcol, name = NULL) +
    labs(title = ttl, subtitle = "Indicator tiles coloured by whether that specification is significant.", x = NULL, y = "Partial r")
  vsave(p2 / tiles(TRUE) + plot_layout(heights = c(1.4, 2)), F, 2, "sig_tiles", h = 8)
  # v3: points coloured by head-size family, no tiles
  p3 <- top() + geom_point(aes(colour = head_family), size = 1.6) +
    geom_hline(yintercept = -r_crit, linetype = "22", colour = "grey45", linewidth = .3) +
    scale_colour_manual(values = c(`Brain tissue` = "#6a4ce2", `None / intracranial (eTIV)` = "#00b894"), name = "Head-size family") +
    labs(title = ttl, subtitle = "Coloured by head-size family; dashed = p = .05.", x = "Specifications ranked by partial r", y = "Partial r")
  vsave(p3, F, 3, "headsize_colour", h = 4.5)
  # v4: curve + marginal histogram
  p4a <- top() + geom_point(aes(colour = sig), size = .8) + scale_colour_manual(values = sigcol, name = NULL) +
    geom_hline(yintercept = -r_crit, linetype = "22", colour = "grey45", linewidth = .3) +
    labs(title = ttl, subtitle = "Right: distribution of the same estimates.", x = "Specifications ranked by partial r", y = "Partial r")
  p4b <- ggplot(d, aes(y = partial_r, fill = sig)) + geom_histogram(binwidth = .0075, colour = "white", linewidth = .15) +
    scale_fill_manual(values = sigcol, guide = "none") + labs(x = "Count", y = NULL) +
    theme_minimal(base_size = 9) + theme(axis.text.y = element_blank(), panel.grid.minor = element_blank())
  vsave(p4a + p4b + plot_layout(widths = c(4, 1)), F, 4, "marginal_hist", h = 4.5)
  # v5: one curve per ROI
  d5 <- d %>% group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rk = row_number()) %>% ungroup()
  p5 <- ggplot(d5, aes(rk, partial_r)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .3) +
    geom_hline(yintercept = -r_crit, linetype = "22", colour = "grey45", linewidth = .3) +
    geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high), colour = col[[reg]], alpha = .15) +
    geom_point(aes(colour = sig), size = .9) + facet_wrap(~ side) + scale_colour_manual(values = sigcol, name = NULL) +
    scale_x_continuous(breaks = NULL) +
    labs(title = ttl, subtitle = "One curve per ROI (192 specifications each); dashed = p = .05.", x = "Ranked within ROI", y = "Partial r") + th()
  vsave(p5, F, 5, "per_roi", h = 4.5)
}
message("25a done")
