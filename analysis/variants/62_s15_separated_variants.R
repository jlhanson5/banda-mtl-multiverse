# 62: S15 (N = 187 vs N = 197 curves) redrawn so observed curves never share a panel with the permutation null.
# Jamie, 2026-12-04: "I think S15_figure_187_vs_197_curves needs to be revised. Why do the permutations gray extend up so
# far? Can you remake this kind of matching [the] other figures?" The old band was the pointwise 95% range of shuffled
# ranked curves (about -.19 to +.18), clipped at +.03, drawn behind the observed curves. Variants only. Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(ggplot2); library(patchwork) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
vs <- function(g, f, w = 13.5, h = 8.5) ggsave(file.path(out, f), g, width = w, height = h, dpi = 200, bg = "white")
acc_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230"); sides <- c("Left", "Right", "Total")
tint <- function(c, k) unname(vapply(c, function(x) colorRampPalette(c("white", x))(10)[k], ""))
pf <- function(p) ifelse(p < .001, "< .001", sub("^0", "", sprintf("%.3f", p)))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 11.5), plot.subtitle = element_text(size = 9.5, colour = "grey25"),
  strip.text = element_text(face = "bold", hjust = 0), strip.text.y = element_text(angle = 0))
xs <- scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1))

d <- bind_rows(rd("core_multiverse_results.csv") %>% filter(sample == "common", primary) %>% transmute(region, side, r = partial_r, N = "187"),
               rd("primary_imputed_results.csv") %>% filter(sample == "imputed", primary) %>% transmute(region, side, r = partial_r, N = "197")) %>%
  group_by(region, side, N) %>% arrange(r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>%
  mutate(side = factor(side, sides), region = factor(region, names(acc_col)))
stopifnot(nrow(d) == 2304, all(count(d, region, side, N)$n == 192))
env <- bind_rows(rd("permutation_by_roi_curve.csv") %>% mutate(N = "187"), rd("permutation_imputed_by_roi_curve.csv") %>% mutate(N = "197")) %>%
  mutate(side = factor(side, sides), region = factor(region, names(acc_col)))
nul <- bind_rows(rd("permutation_by_roi_null.csv") %>% mutate(N = "187"), rd("permutation_imputed_by_roi_null.csv") %>% mutate(N = "197")) %>%
  mutate(side = factor(side, sides), region = factor(region, names(acc_col)))
ps <- bind_rows(rd("permutation_by_roi_summary.csv") %>% mutate(N = "187"), rd("permutation_imputed_by_roi_summary.csv") %>% mutate(N = "197")) %>%
  mutate(side = factor(side, sides), region = factor(region, names(acc_col)))
stopifnot(nrow(env) == 2304, nrow(ps) == 12, all(count(nul, region, side, N)$n == 2000))
chk <- d %>% group_by(region, side, N) %>% summarise(m = median(r), .groups = "drop") %>% inner_join(ps, by = c("region", "side", "N"))
stopifnot(max(abs(chk$m - chk$median_pr)) < 1e-6)
pw <- ps %>% select(region, side, N, median_pr, p_median_pr) %>% pivot_wider(names_from = N, values_from = c(median_pr, p_median_pr)) %>%
  mutate(lab = sprintf("median r %s / %s; p %s / %s", rf(median_pr_187), rf(median_pr_197), pf(p_median_pr_187), pf(p_median_pr_197)))
pt <- filter(d, N == "197", rank %% 6 == 1 | rank == 192)
ttl <- "Complete case (N = 187) vs covariates imputed (N = 197)"
cap <- "N = 197: race, parental education and puberty imputed (m = 20), pooled by Rubin's rules.\nPermutation: stress shuffled 2,000 times (for N = 197, in every imputation); one-sided p for the median r."
lim_obs <- range(d$r) + c(-.01, .01)

# observed panel: N = 187 line, N = 197 points, region colour
obs_panel <- function(dd, pp, acc, title, ylab, sub = TRUE) ggplot(dd, aes(rank, r)) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_line(data = filter(dd, N == "187"), colour = tint(acc, 6), linewidth = .9) +
  geom_point(data = filter(dd, N == "197", rank %% 6 == 1 | rank == 192), aes(fill = I(acc)), shape = 21, colour = "white", size = 1.9, stroke = .3) +
  xs + coord_cartesian(ylim = lim_obs) + labs(title = title, subtitle = if (sub) pp$lab else NULL, x = "Rank (of 192)", y = ylab) + th

# ---- 01: observed only, 2 x 3; medians and permutation p printed (nulls are in Figs 1-2 and S13-S14)
g <- ggplot(d, aes(rank, r)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_line(data = filter(d, N == "187"), aes(colour = region), linewidth = .9) +
  geom_point(data = pt, aes(fill = region), shape = 21, colour = "white", size = 1.9, stroke = .3) +
  geom_text(data = pw, aes(x = 1, y = Inf, label = lab), hjust = 0, vjust = 1.5, size = 2.9, colour = "grey15") +
  facet_grid(region ~ side) + scale_colour_manual(values = sapply(acc_col, tint, 6), guide = "none") + scale_fill_manual(values = acc_col, guide = "none") +
  xs + coord_cartesian(ylim = c(lim_obs[1], .02)) +
  labs(title = ttl, subtitle = "Line = N = 187; points = N = 197 (every 6th rank). Each panel: median r and permutation p, N = 187 / N = 197.\nThe shuffled-stress results are shown in Figures 1-2 (N = 187) and S13-S14 (N = 197).",
       x = "Rank (of 192)", y = "Partial r (stress, volume)", caption = cap) + th
vs(g, "AA_s15_01_observed_only.png", w = 10, h = 6.6)

# ---- 02: per ROI, observed | null medians for both N (mirrored histograms) with the two observed medians
nmh <- function(reg, s) {
  nn <- filter(nul, region == reg, side == s); q <- filter(ps, region == reg, side == s); acc <- acc_col[[reg]]
  ggplot(nn, aes(median_pr, fill = N)) + geom_histogram(aes(y = after_stat(ifelse(fill == "187", 1, -1) * count)), bins = 40, position = "identity", colour = "white", linewidth = .1) +
    geom_vline(data = q, aes(xintercept = median_pr, linetype = N), colour = acc, linewidth = .7) +
    scale_fill_manual(values = c(`187` = "grey60", `197` = "grey80"), guide = "none") + scale_linetype_manual(values = c(`187` = "solid", `197` = "22"), guide = "none") +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = .3) +
    annotate("text", x = Inf, y = Inf, label = "N = 187", hjust = 1.1, vjust = 1.3, size = 2.6) + annotate("text", x = Inf, y = -Inf, label = "N = 197", hjust = 1.1, vjust = -.6, size = 2.6) +
    labs(title = " ", subtitle = " ", x = "Shuffled medians", y = NULL) + th + theme(axis.text.y = element_blank(), panel.grid = element_blank())
}
rows <- map(names(acc_col), function(reg) map(sides, function(s) {
  dd <- filter(d, region == reg, side == s); pp <- filter(pw, region == reg, side == s)
  list(obs_panel(dd, pp, acc_col[[reg]], paste(s, tolower(reg)), if (s == "Left") "Partial r" else NULL), nmh(reg, s))
}))
g <- wrap_plots(unlist(unlist(rows, recursive = FALSE), recursive = FALSE), ncol = 6, widths = rep(c(3, 1.4), 3)) +
  plot_annotation(title = paste0(ttl, ": curves and their permutation nulls"),
    subtitle = "Each ROI: observed curves (line = N = 187, points = every 6th rank at N = 197) and, beside them, the 2,000 shuffled medians\n(N = 187 above the axis, N = 197 below). Coloured lines = observed medians (solid = N = 187, dashed = N = 197).",
    caption = cap, theme = th)
vs(g, "AA_s15_02_curve_plus_null_medians.png", w = 14, h = 8)

# ---- 03: Figure 1-2 layout for both N: observed | shuffled ranked curves (187 ribbon, 197 outline) | null medians
shuf <- function(reg, s) {
  e <- filter(env, region == reg, side == s); q <- filter(ps, region == reg, side == s); acc <- acc_col[[reg]]
  ggplot(e, aes(rank)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
    geom_ribbon(data = filter(e, N == "187"), aes(ymin = lo, ymax = hi), fill = "grey87") +
    geom_line(data = filter(e, N == "197"), aes(y = lo), colour = "grey45", linetype = "22", linewidth = .35) +
    geom_line(data = filter(e, N == "197"), aes(y = hi), colour = "grey45", linetype = "22", linewidth = .35) +
    geom_hline(data = q, aes(yintercept = median_pr, linetype = N), colour = acc, linewidth = .6) +
    scale_linetype_manual(values = c(`187` = "solid", `197` = "22"), guide = "none") +
    xs + coord_cartesian(ylim = range(c(env$lo, env$hi, d$r))) + labs(title = "Shuffled stress", subtitle = " ", x = "Rank", y = NULL) + th + theme(axis.text.y = element_blank())
}
lim3 <- range(c(env$lo, env$hi, d$r))
rows3 <- map(names(acc_col), function(reg) map(sides, function(s) {
  dd <- filter(d, region == reg, side == s); pp <- filter(pw, region == reg, side == s)
  list(obs_panel(dd, pp, acc_col[[reg]], paste(s, tolower(reg)), if (s == "Left") "Partial r" else NULL) + coord_cartesian(ylim = lim3), shuf(reg, s))
}))
g <- wrap_plots(unlist(unlist(rows3, recursive = FALSE), recursive = FALSE), ncol = 6, widths = rep(c(3, 1.6), 3)) +
  plot_annotation(title = paste0(ttl, ": in the layout of Figures 1-2"),
    subtitle = "Each ROI: observed curves (left) and, on the same y-axis, what 2,000 shuffles of stress give when ranked the same way (right):\ngrey = N = 187, dashed outline = N = 197. Coloured lines on the right = observed medians (solid = N = 187, dashed = N = 197).",
    caption = cap, theme = th)
vs(g, "AA_s15_03_fig12_layout.png", w = 14, h = 8.5)

# ---- 04: observed curves (top) and a separate panel of permutation p values (bottom)
pp4 <- ps %>% mutate(roi = factor(paste(side, tolower(region)), paste(rep(sides, 2), rep(tolower(names(acc_col)), each = 3))))
top <- ggplot(d, aes(rank, r)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_line(data = filter(d, N == "187"), aes(colour = region), linewidth = .9) +
  geom_point(data = pt, aes(fill = region), shape = 21, colour = "white", size = 1.7, stroke = .3) +
  facet_grid(region ~ side) + scale_colour_manual(values = sapply(acc_col, tint, 6), guide = "none") + scale_fill_manual(values = acc_col, guide = "none") +
  xs + coord_cartesian(ylim = c(lim_obs[1], .02)) + labs(x = "Rank (of 192)", y = "Partial r") + th
bot <- ggplot(pp4, aes(p_median_pr, roi)) + geom_vline(xintercept = .05, linetype = "dotted", colour = "grey40") +
  geom_line(aes(group = roi), colour = "grey70") + geom_point(aes(shape = N, colour = region), size = 2.6, stroke = 1) +
  scale_shape_manual(values = c(`187` = 16, `197` = 1), labels = c("N = 187", "N = 197"), name = NULL) + scale_colour_manual(values = acc_col, guide = "none") +
  scale_y_discrete(limits = rev) + scale_x_continuous(limits = c(0, .15)) + labs(x = "Permutation p for the median r (one-sided)", y = NULL) + th + theme(legend.position = "top")
g <- (top / bot) + plot_layout(heights = c(2.2, 1)) +
  plot_annotation(title = ttl, subtitle = "Top: line = N = 187, points = N = 197 (every 6th rank). Bottom: permutation p for each ROI's median r; dotted = .05.", caption = cap, theme = th)
vs(g, "AA_s15_04_curves_and_p.png", w = 10, h = 9)

# ---- 05: change by rank (N = 197 minus N = 187), plus p labels
dd5 <- d %>% select(region, side, rank, N, r) %>% pivot_wider(names_from = N, values_from = r) %>% mutate(dr = `197` - `187`)
g <- ggplot(dd5, aes(rank, dr, colour = region)) + geom_hline(yintercept = 0, colour = "grey45") + geom_line(linewidth = .8) +
  geom_text(data = pw, aes(x = 1, y = Inf, label = lab), hjust = 0, vjust = 1.5, size = 2.8, colour = "grey15", inherit.aes = FALSE) +
  facet_grid(region ~ side) + scale_colour_manual(values = acc_col, guide = "none") + xs +
  labs(title = ttl, subtitle = "Difference between the two ranked curves at each rank (N = 197 minus N = 187); below zero = more negative with imputation.\nEach panel: median r and permutation p, N = 187 / N = 197.",
       x = "Rank (of 192)", y = "Change in partial r", caption = cap) + th
vs(g, "AA_s15_05_difference.png", w = 10, h = 6.6)
print(pw %>% select(region, side, lab))
cat("62 done.\n")
