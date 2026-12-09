# 57: candidate new supplementary figures for two reviewer issues that had no figure. Jamie, 2026-12-03: "Issues raised
# by reviewers that I might need to add figures for" -> recommended (1) the distribution of stress by diagnostic group
# (R1.7 skew; R2.7 / R3 clinical composition and adversity exposure) and (2) the effect with vs without CAT12 for each
# specification pair (R1.4, R2.4) -> "Yes, draw both". Variants only. Run from the project root.
suppressMessages(source("analysis/00_data.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
out <- "figures_review/3_variants"; o <- "output"
red <- "#c0392b"; ora <- "#f47230"; ink <- "grey15"; mute <- "grey40"
gcol <- c(Control = "grey55", Anxiety = "#2f7f8f", Depression = "#6b4c9a")
th <- theme_minimal(base_size = 11.5) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 10, colour = "grey25"),
  plot.caption = element_text(size = 8.8, colour = mute, hjust = 0))
cw <- function(x, n = 120) paste(strwrap(x, n), collapse = "\n")
vs <- function(g, f, w = 9, h = 5.5) ggsave(file.path(out, f), g, width = w, height = h, dpi = 200, bg = "white")

# ---------------------------------------------------------------- (1) stress distribution
d <- data_common %>% select(stressth, phenotype) %>% mutate(g = phenotype)
stopifnot(nrow(d) == 187, !anyNA(d$stressth))
sk <- function(x) mean((x - mean(x))^3) / sd(x)^3
w95 <- quantile(d$stressth, .95); kw <- kruskal.test(stressth ~ g, d)
med <- d %>% group_by(g) %>% summarise(n = n(), med = median(stressth), q1 = quantile(stressth, .25), q3 = quantile(stressth, .75), .groups = "drop")
pfmt <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
capS <- sprintf("STRAIN Total Lifetime Stressor Severity, N = 187. Skewness %.2f. Dashed = 95th percentile (%.0f), the winsorizing cut-off. Groups differ: Kruskal-Wallis %s.",
                sk(d$stressth), w95, pfmt(kw$p.value)) %>% cw(125)
ttlS <- "Lifetime stress severity in the analytic sample"
xl <- "Total lifetime stressor severity (STRAIN)"
glab <- setNames(sprintf("%s (n = %d, median %.0f)", med$g, med$n, med$med), med$g)

g <- ggplot(d, aes(stressth)) + geom_histogram(binwidth = 8, boundary = 0, fill = "grey70", colour = "white") +
  geom_vline(xintercept = median(d$stressth), colour = ink, linewidth = .6) + geom_vline(xintercept = w95, colour = ink, linetype = "dashed") +
  annotate("text", x = median(d$stressth), y = Inf, label = paste0(" median ", median(d$stressth)), hjust = 0, vjust = 1.5, size = 3.2) +
  labs(title = ttlS, subtitle = "All participants", x = xl, y = "Participants", caption = capS) + th
vs(g, "T_stress_01_histogram.png")

g <- ggplot(d, aes(stressth, fill = g)) + geom_histogram(binwidth = 8, boundary = 0, colour = "white") +
  geom_vline(xintercept = w95, colour = ink, linetype = "dashed") +
  geom_vline(data = med, aes(xintercept = med), colour = ink, linewidth = .6) +
  facet_wrap(~ g, ncol = 1, labeller = as_labeller(glab)) + scale_fill_manual(values = gcol, guide = "none") +
  labs(title = ttlS, subtitle = "By diagnostic group (solid = group median)", x = xl, y = "Participants", caption = capS) + th +
  theme(strip.text = element_text(hjust = 0, face = "bold"))
vs(g, "T_stress_02_hist_by_group.png", h = 7)

set.seed(1)
g <- ggplot(d, aes(stressth, g, colour = g)) +
  geom_boxplot(width = .35, outlier.shape = NA, colour = "grey30", fill = NA) +
  geom_jitter(height = .12, width = 0, size = 1.8, alpha = .65) +
  geom_vline(xintercept = w95, colour = ink, linetype = "dashed") +
  scale_colour_manual(values = gcol, guide = "none") + scale_y_discrete(limits = rev, labels = glab) +
  labs(title = ttlS, subtitle = "Each point one participant; box = median and interquartile range", x = xl, y = NULL, caption = capS) + th
vs(g, "T_stress_03_points_box.png", h = 4.8)

g <- ggplot(d, aes(stressth, colour = g, fill = g)) + geom_density(alpha = .12, linewidth = .8, adjust = .9) +
  geom_rug(alpha = .5, length = unit(.025, "npc")) + geom_vline(xintercept = w95, colour = ink, linetype = "dashed") +
  scale_colour_manual(values = gcol, labels = glab, name = NULL) + scale_fill_manual(values = gcol, labels = glab, name = NULL) +
  labs(title = ttlS, subtitle = "Smoothed distribution by diagnostic group; ticks = individual participants", x = xl, y = "Density", caption = capS) + th +
  theme(legend.position = "inside", legend.position.inside = c(.8, .75))
vs(g, "T_stress_04_density.png")

g <- ggplot(d, aes(stressth, colour = g)) + stat_ecdf(linewidth = .9) + geom_vline(xintercept = w95, colour = ink, linetype = "dashed") +
  scale_colour_manual(values = gcol, labels = glab, name = NULL) + scale_y_continuous(labels = scales::percent) +
  labs(title = ttlS, subtitle = "Cumulative share of each group at or below each severity score", x = xl, y = "Participants at or below", caption = capS) + th +
  theme(legend.position = "inside", legend.position.inside = c(.75, .3))
vs(g, "T_stress_05_ecdf.png")

d2 <- bind_rows(mutate(d, v = stressth, k = "Raw (primary)"), mutate(d, v = pmin(stressth, w95), k = "Winsorized at the 95th percentile"))
g <- ggplot(d2, aes(v, fill = g)) + geom_histogram(binwidth = 8, boundary = 0, colour = "white") +
  geom_vline(xintercept = w95, colour = ink, linetype = "dashed") + facet_wrap(~ k, nrow = 1) + scale_fill_manual(values = gcol, name = NULL) +
  labs(title = ttlS, subtitle = "The two stress scalings in the primary multiverse, stacked by diagnostic group", x = xl, y = "Participants", caption = capS) + th +
  theme(legend.position = "top", strip.text = element_text(hjust = 0, face = "bold"))
vs(g, "T_stress_06_raw_vs_winsor.png", w = 10)

# ---------------------------------------------------------------- (2) with vs without CAT12
r <- read.csv(file.path(o, "core_multiverse_results.csv")) %>% filter(sample == "common", primary)
k <- c("region", "side", "head", "race", "parent_educ", "clinical", "transform")
pr <- inner_join(filter(r, !cat12) %>% select(all_of(k), r0 = partial_r, p0 = p),
                 filter(r, cat12) %>% select(all_of(k), r1 = partial_r, p1 = p), by = k)
stopifnot(nrow(pr) == 576)
pr <- pr %>% mutate(dr = r1 - r0, flip = (p0 < .05) != (p1 < .05), roi = paste(side, tolower(region)))
md <- max(abs(pr$dr)); nfl <- sum(pr$flip); rr <- cor(pr$r0, pr$r1)
capC <- sprintf("576 pairs of specifications (both regions) identical except for CAT12 image quality. Largest change in partial r: %.4f; correlation %.4f; %d of 576 pairs change side of p = .05. N = 187.", md, rr, nfl) %>% cw(100)
ttlC <- "Adding CAT12 image quality barely changes the estimates"
rc <- c(Amygdala = red, Hippocampus = ora)

g <- ggplot(pr, aes(r0, r1, colour = region)) + geom_abline(slope = 1, intercept = 0, colour = "grey60") +
  geom_point(size = 1.4, alpha = .6) + scale_colour_manual(values = rc, name = NULL) + coord_equal() +
  labs(title = ttlC, subtitle = "Each point one specification pair; on the line = no change", x = "Partial r without CAT12", y = "Partial r with CAT12", caption = capC) + th +
  theme(legend.position = "inside", legend.position.inside = c(.2, .85))
vs(g, "U_cat12_01_scatter.png", w = 7.5, h = 7)

g <- ggplot(pr, aes((r0 + r1) / 2, dr, colour = region)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(size = 1.4, alpha = .6) + scale_colour_manual(values = rc, name = NULL) +
  labs(title = ttlC, subtitle = "Change against size: with minus without CAT12 (note the y-axis scale)", x = "Mean partial r of the pair", y = "Change in partial r", caption = capC) + th +
  theme(legend.position = "top")
vs(g, "U_cat12_02_difference.png")

g <- ggplot(pr, aes(dr, fill = region)) + geom_histogram(bins = 40, colour = "white") + geom_vline(xintercept = 0, colour = ink) +
  scale_fill_manual(values = rc, name = NULL) + facet_wrap(~ region, ncol = 1) +
  labs(title = ttlC, subtitle = "Change in partial r when CAT12 is added (with minus without)", x = "Change in partial r", y = "Specification pairs", caption = capC) + th +
  theme(legend.position = "none", strip.text = element_text(hjust = 0, face = "bold"))
vs(g, "U_cat12_03_hist_change.png", h = 6)

pl <- pr %>% mutate(id = row_number()) %>% tidyr::pivot_longer(c(r0, r1), names_to = "w", values_to = "r") %>%
  mutate(w = factor(ifelse(w == "r0", "Without", "With"), c("Without", "With")), roi = factor(roi, unique(pr$roi)))
g <- ggplot(pl, aes(w, r, group = id, colour = region)) + geom_line(alpha = .25, linewidth = .3) + geom_point(size = .7, alpha = .5) +
  geom_hline(yintercept = 0, colour = "grey60") + facet_wrap(~ roi, nrow = 2) + scale_colour_manual(values = rc, guide = "none") +
  labs(title = ttlC, subtitle = "Each line one specification pair (96 per ROI): flat lines = no change", x = "CAT12 image quality", y = "Partial r", caption = capC) + th +
  theme(strip.text = element_text(hjust = 0, face = "bold"))
vs(g, "U_cat12_04_slopes.png", w = 10, h = 6.5)

g <- ggplot(pr, aes(p0, p1, colour = region)) + geom_abline(slope = 1, intercept = 0, colour = "grey60") +
  geom_vline(xintercept = .05, linetype = "dotted") + geom_hline(yintercept = .05, linetype = "dotted") +
  geom_point(aes(shape = flip), size = 1.6, alpha = .7) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), labels = c("same side of .05", "changes side"), name = NULL) +
  scale_x_log10() + scale_y_log10() + scale_colour_manual(values = rc, name = NULL) + coord_equal() +
  labs(title = ttlC, subtitle = "p values with and without CAT12 (log scale); dotted = .05", x = "p without CAT12", y = "p with CAT12", caption = capC) + th +
  theme(legend.position = "top")
vs(g, "U_cat12_05_pvalues.png", w = 7.5, h = 7.5)
# ---------------------------------------------------------------- (3) STRAIN intercorrelations (Jamie mid-turn: "and also
# do a heatmap version of the STRAIN intercorrelations")
sv <- c(stressth = "Total severity", evntth = "Event severity", diffth = "Difficulty severity",
        stressct = "Total count", evntct = "Event count", diffct = "Difficulty count")
stopifnot(all(names(sv) %in% names(data_common)))
cm <- function(meth) { m <- cor(data_common[names(sv)], method = meth, use = "pairwise.complete.obs"); dimnames(m) <- list(sv, sv); m }
long <- function(m, lower = TRUE) as.data.frame(as.table(m)) %>% setNames(c("a", "b", "r")) %>%
  mutate(i = match(a, sv), j = match(b, sv)) %>% filter(if (lower) i <= j else TRUE) %>%
  mutate(a = factor(a, sv), b = factor(b, rev(sv)))
capH <- "STRAIN lifetime summary scores, N = 187. Severity sums the rated severity of each stressor; count is the number of stressors. Events = acute; difficulties = chronic." %>% cw(100)
hm <- function(dd, sub, f, scale_lo = 0, w = 7.5, h = 6.4) {
  g <- ggplot(dd, aes(a, b, fill = r)) + geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = rf(r), colour = r > .88), size = 3.6) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ink), guide = "none") +
    scale_fill_gradient(low = "#f7f4f9", high = "#3f2a6b", limits = c(scale_lo, 1), name = "r") +
    coord_equal() +
    labs(title = "How the six STRAIN scores relate", subtitle = sub, x = NULL, y = NULL, caption = capH) + th +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1), plot.caption = element_text(hjust = 0))
  vs(g, f, w = w, h = h)
}
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
mp <- cm("pearson"); ms <- cm("spearman"); lo <- floor(min(mp, ms) * 10) / 10
hm(long(mp), "Pearson correlations (lower triangle)", "V_strain_01_pearson_lower.png", lo)
hm(long(ms), "Spearman (rank) correlations, robust to the skew (lower triangle)", "V_strain_02_spearman_lower.png", lo)
hm(long(mp, FALSE), "Pearson correlations, full matrix", "V_strain_03_pearson_full.png", lo)
both <- as.data.frame(as.table(mp)) %>% setNames(c("a", "b", "r")) %>% mutate(rs = as.vector(ms), i = match(a, sv), j = match(b, sv)) %>%
  mutate(r = ifelse(i < j, r, ifelse(i > j, rs, 1)), a = factor(a, sv), b = factor(b, rev(sv)))
hm(both, "Lower triangle Pearson, upper triangle Spearman", "V_strain_04_pearson_spearman.png", lo)
cat("Spearman range off-diagonal:", round(range(ms[lower.tri(ms)]), 2), " Pearson:", round(range(mp[lower.tri(mp)]), 2), "\n")
cat(sprintf("57 done. max|dr| = %.5f, flips = %d, KW p = %.4f\n", md, nfl, kw$p.value))
