# 48: variations on K1 (overlaid N = 187 vs N = 197 specification curves with permutation null bands).
# Jamie, 2026-12-03: "Any other variations of this? I don't really like it as is".
# Same inputs as 45. Variations keep the chart type (ranked curves + null band) and change scale, layout and styling.
# Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; F <- "N_curves"
vs <- function(g, k, nm, w = 10, h = 6.6) ggsave(file.path(out, sprintf("%s_%02d_%s.png", F, k, nm)), g, width = w, height = h, dpi = 200, bg = "white")
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
tint <- function(c, k) unname(vapply(c, function(x) grDevices::colorRampPalette(c("white", x))(10)[k], ""))
f2 <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x)); fp3 <- function(p) sub("^0", "", sprintf("%.3f", p))
cc <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary) %>% transmute(region, side, r = partial_r, N = "N = 187")
mi <- rd("primary_imputed_results.csv") %>% transmute(region, side, r = partial_r, N = "N = 197")
d <- bind_rows(cc, mi) %>% group_by(region, side, N) %>% arrange(r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>%
  mutate(side = factor(side, c("Left", "Right", "Total")), region = factor(region, names(reg_col)), k = paste(N, region))
stopifnot(nrow(d) == 2304, all(count(d, region, side, N)$n == 192))
nul <- bind_rows(rd("permutation_by_roi_curve.csv") %>% mutate(N = "N = 187"), rd("permutation_imputed_by_roi_curve.csv") %>% mutate(N = "N = 197")) %>%
  mutate(side = factor(side, levels(d$side)), region = factor(region, names(reg_col)))
stopifnot(nrow(nul) == 2304)
ps <- bind_rows(rd("permutation_by_roi_summary.csv") %>% mutate(N = "187"), rd("permutation_imputed_by_roi_summary.csv") %>% mutate(N = "197")) %>%
  select(region, side, N, median_pr, p_median_pr) %>% pivot_wider(names_from = N, values_from = c(median_pr, p_median_pr)) %>%
  mutate(side = factor(side, levels(d$side)), region = factor(region, names(reg_col)),
         lab = sprintf("median r %s / %s\nperm p %s / %s", f2(median_pr_187), f2(median_pr_197), fp3(p_median_pr_187), fp3(p_median_pr_197)),
         lab1 = sprintf("perm p = %s / %s", fp3(p_median_pr_187), fp3(p_median_pr_197)))
# check medians against the curves
chk <- d %>% group_by(region, side, N) %>% summarise(m = median(r), .groups = "drop") %>% pivot_wider(names_from = N, values_from = m) %>% inner_join(ps, by = c("region", "side"))
stopifnot(max(abs(chk$`N = 187` - chk$median_pr_187)) < 1e-6, max(abs(chk$`N = 197` - chk$median_pr_197)) < 1e-6)
dfr <- 187 - 9; rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
lc <- c(`N = 187 Amygdala` = tint("#c0392b", 5), `N = 197 Amygdala` = "#c0392b", `N = 187 Hippocampus` = tint("#f47230", 5), `N = 197 Hippocampus` = "#f47230")
ttl <- "Complete case (N = 187) vs covariates imputed (N = 197): specification curves"
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11.5),
  plot.subtitle = element_text(size = 9, colour = "grey30"), strip.text = element_text(face = "bold", size = 10),
  strip.text.y = element_text(angle = 0), legend.position = "top")
yz <- coord_cartesian(ylim = c(-.25, .03))
hl <- list(geom_hline(yintercept = 0, colour = "grey45", linewidth = .35), geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted"))
sx <- scale_x_continuous(breaks = c(1, 96, 192)); sy <- scale_y_continuous(labels = f2)
lines <- list(geom_line(data = d, aes(rank, r, colour = k, linetype = N), linewidth = .8),
  scale_colour_manual(values = lc, guide = "none"), scale_linetype_manual(values = c(`N = 187` = "solid", `N = 197` = "22"), name = NULL),
  guides(linetype = guide_legend(override.aes = list(colour = c("grey65", "grey15")))))
n187 <- filter(nul, N == "N = 187"); n197 <- filter(nul, N == "N = 197")
pl <- "Permutation p for the median r, N = 187 / N = 197 (2,000 shuffles; for N = 197, in every imputation)."

# 01: K1 zoomed to where the data are (null band clipped at the top)
g <- ggplot() + geom_ribbon(data = n187, aes(rank, ymin = lo, ymax = hi), fill = "grey88") +
  geom_line(data = n197, aes(rank, lo), colour = "grey50", linewidth = .3, linetype = "22") + hl + lines +
  geom_text(data = ps, aes(x = 192, y = .025, label = lab), hjust = 1, vjust = 1, size = 2.5, lineheight = .9, colour = "grey15") +
  facet_grid(region ~ side) + yz + sx + sy + labs(x = "Rank (of 192)", y = "Partial r", title = ttl,
  subtitle = paste0("Pale solid = N = 187; dark dashed = N = 197. Grey = middle 95% of permuted curves (N = 187); thin dashed = its lower edge at N = 197.\nDotted = approximate p = .05.\n", pl)) + th
vs(g, 1, "zoomed")

# 02: only the lower 2.5% edge of the null (the relevant side), no band
g <- ggplot() + hl +
  geom_line(data = nul, aes(rank, lo, linetype = N), colour = "grey40", linewidth = .45, show.legend = FALSE) + lines +
  geom_text(data = ps, aes(x = 192, y = .025, label = lab), hjust = 1, vjust = 1, size = 2.5, lineheight = .9, colour = "grey15") +
  facet_grid(region ~ side) + yz + sx + sy + labs(x = "Rank (of 192)", y = "Partial r", title = ttl,
  subtitle = paste0("Pale solid = N = 187; dark dashed = N = 197. Grey lines = 2.5th percentile of permuted curves (solid N = 187, dashed N = 197):\na curve below its grey line is stronger than chance at that rank. Dotted = approximate p = .05.\n", pl)) + th
vs(g, 2, "lower_edge_only")

# 03: region-tinted null band, zoomed
g <- ggplot() + geom_ribbon(data = n187, aes(rank, ymin = lo, ymax = hi, fill = region), alpha = .13) +
  geom_line(data = n197, aes(rank, lo), colour = "grey45", linewidth = .3, linetype = "22") + hl + lines +
  scale_fill_manual(values = reg_col, guide = "none") +
  geom_text(data = ps, aes(x = 192, y = .025, label = lab), hjust = 1, vjust = 1, size = 2.5, lineheight = .9, colour = "grey15") +
  facet_grid(region ~ side) + yz + sx + sy + labs(x = "Rank (of 192)", y = "Partial r", title = ttl,
  subtitle = paste0("Pale solid = N = 187; dark dashed = N = 197. Tinted band = middle 95% of permuted curves (N = 187); thin dashed = its lower edge at N = 197.\nDotted = approximate p = .05.\n", pl)) + th
vs(g, 3, "tinted_band")

# 04: shade the gap where the observed curve (N = 187) falls below the null
gap <- d %>% filter(N == "N = 187") %>% inner_join(n187 %>% select(region, side, rank, lo), by = c("region", "side", "rank")) %>% mutate(top = lo, bot = pmin(r, lo))
g <- ggplot() + geom_ribbon(data = n187, aes(rank, ymin = lo, ymax = hi), fill = "grey92") +
  geom_ribbon(data = gap, aes(rank, ymin = bot, ymax = top, fill = region), alpha = .25) + hl + lines +
  scale_fill_manual(values = reg_col, guide = "none") +
  geom_text(data = ps, aes(x = 192, y = .025, label = lab), hjust = 1, vjust = 1, size = 2.5, lineheight = .9, colour = "grey15") +
  facet_grid(region ~ side) + yz + sx + sy + labs(x = "Rank (of 192)", y = "Partial r", title = ttl,
  subtitle = paste0("Pale solid = N = 187; dark dashed = N = 197. Grey = middle 95% of permuted curves (N = 187).\nColoured fill = where the N = 187 curve is beyond the null. Dotted = approximate p = .05.\n", pl)) + th
vs(g, 4, "gap_shaded")

# 05: transposed: one column per region, one row per ROI side
g <- ggplot() + geom_ribbon(data = n187, aes(rank, ymin = lo, ymax = hi), fill = "grey90") +
  geom_line(data = n197, aes(rank, lo), colour = "grey50", linewidth = .3, linetype = "22") + hl + lines +
  geom_text(data = ps, aes(x = 192, y = .025, label = lab), hjust = 1, vjust = 1, size = 2.5, lineheight = .9, colour = "grey15") +
  facet_grid(side ~ region) + yz + sx + sy + labs(x = "Rank (of 192)", y = "Partial r", title = ttl,
  subtitle = paste0("Pale solid = N = 187; dark dashed = N = 197. Grey = middle 95% of permuted curves (N = 187);\nthin dashed = its lower edge at N = 197. Dotted = approximate p = .05.\n", pl)) + th
vs(g, 5, "regions_as_columns", w = 8, h = 8.5)

# 06: both samples solid (light vs dark), each with its own tinted null lower edge; legend by colour
d6 <- d %>% mutate(kk = paste(N, region))
g <- ggplot() + geom_ribbon(data = n187, aes(rank, ymin = lo, ymax = hi), fill = "grey93") + hl +
  geom_line(data = nul, aes(rank, lo, colour = paste(N, region)), linewidth = .35, linetype = "22", inherit.aes = FALSE) +
  geom_line(data = d6, aes(rank, r, colour = kk), linewidth = .85) +
  scale_colour_manual(values = lc, breaks = c("N = 187 Amygdala", "N = 197 Amygdala"), labels = c("N = 187 (light)", "N = 197 (dark)"), name = NULL) +
  geom_text(data = ps, aes(x = 192, y = .025, label = lab), hjust = 1, vjust = 1, size = 2.5, lineheight = .9, colour = "grey15") +
  facet_grid(region ~ side) + yz + sx + sy + labs(x = "Rank (of 192)", y = "Partial r", title = ttl,
  subtitle = paste0("Both samples solid: light = N = 187, dark = N = 197. Dashed = 2.5th percentile of permuted curves in matching shade;\ngrey = middle 95% of permuted curves (N = 187). Dotted = approximate p = .05.\n", pl)) + th
vs(g, 6, "both_solid_light_dark")

# 07: N = 197 as points (every 6th rank) over the N = 187 line; short subtitle; one-line p labels
pt <- d %>% filter(N == "N = 197", rank %% 6 == 1 | rank == 192)
g <- ggplot() + geom_ribbon(data = n187, aes(rank, ymin = lo, ymax = hi), fill = "grey90") + hl +
  geom_line(data = filter(d, N == "N = 187"), aes(rank, r, colour = region), linewidth = .9) +
  geom_point(data = pt, aes(rank, r, fill = region), shape = 21, colour = "white", size = 1.9, stroke = .3) +
  scale_colour_manual(values = sapply(reg_col, tint, 6), guide = "none") + scale_fill_manual(values = reg_col, guide = "none") +
  geom_text(data = ps, aes(x = 192, y = .025, label = lab1), hjust = 1, vjust = 1, size = 2.6, colour = "grey15") +
  facet_grid(region ~ side) + yz + sx + sy + labs(x = "Rank (of 192)", y = "Partial r", title = ttl,
  subtitle = paste0("Line = N = 187; points = N = 197 (every 6th rank). Grey = middle 95% of permuted curves (N = 187). Dotted = approximate p = .05.\n", pl)) + th
vs(g, 7, "imputed_as_points")
# supplement figure (Jamie, 2026-12-03: "do 07 N = 187 as a line, N = 197 as points; one-line permutation p per panel")
# Retired 2026-12-04 (Jamie picked "AA_s15_04"): S15 is now drawn by analysis/63_supplement_s15.R.
if (FALSE) ggsave(file.path(o, "figure_187_vs_197_curves.png"), g, width = 10, height = 6.6, dpi = 300, bg = "white")

# 08: single row, three panels per region stacked as two figures sharing one legend (regions in colour, all six in one row)
g <- ggplot() + geom_ribbon(data = n187, aes(rank, ymin = lo, ymax = hi), fill = "grey90") +
  geom_line(data = n197, aes(rank, lo), colour = "grey50", linewidth = .3, linetype = "22") + hl + lines +
  geom_text(data = ps, aes(x = 192, y = .025, label = lab), hjust = 1, vjust = 1, size = 2.3, lineheight = .9, colour = "grey15") +
  facet_wrap(~ region + side, nrow = 1, labeller = function(x) list(paste(x$side, tolower(x$region)))) + yz + sx + sy +
  labs(x = "Rank (of 192)", y = "Partial r", title = ttl,
  subtitle = paste0("Pale solid = N = 187; dark dashed = N = 197. Grey = middle 95% of permuted curves (N = 187); thin dashed = its lower edge at N = 197.\nDotted = approximate p = .05.\n", pl)) + th
vs(g, 8, "one_row", w = 13, h = 4.2)
cat("48 done\n")
