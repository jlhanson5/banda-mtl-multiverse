# 45: the overlaid N = 187 vs N = 197 specification curves (supplement; 41 v08) with uncertainty added.
# Jamie, 2026-12-03: "with N = 187 vs 197 curves overlaid ... I feel like we need some CIs or permutations".
# K1 = permutation null bands; K2 = 95% CIs of each ranked specification; K3 = both.
# CIs: Fisher z, SE = 1/sqrt(df_resid - 1) (N = 197: complete-data SE, as in 33; ignores between-imputation
# variance). Null bands: middle 95% of 2,000 permuted ranked curves (30 / 33 outputs). Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
tint <- function(c, k) unname(vapply(c, function(x) grDevices::colorRampPalette(c("white", x))(10)[k], ""))
f2 <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x)); fp3 <- function(p) sub("^0", "", sprintf("%.3f", p))
cc <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary) %>%
  transmute(region, side, r = partial_r, lo = pr_ci_low, hi = pr_ci_high, N = "N = 187")
mi <- rd("primary_imputed_results.csv") %>% mutate(z = atanh(partial_r), se = 1 / sqrt(df_resid - 1)) %>%
  transmute(region, side, r = partial_r, lo = tanh(z - qnorm(.975) * se), hi = tanh(z + qnorm(.975) * se), N = "N = 197")
d <- bind_rows(cc, mi) %>% group_by(region, side, N) %>% arrange(r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>%
  mutate(side = factor(side, c("Left", "Right", "Total")), k = paste(N, region))
stopifnot(nrow(d) == 2304, all(count(d, region, side, N)$n == 192))
nul <- bind_rows(rd("permutation_by_roi_curve.csv") %>% mutate(N = "N = 187"), rd("permutation_imputed_by_roi_curve.csv") %>% mutate(N = "N = 197")) %>%
  mutate(side = factor(side, levels(d$side)))
stopifnot(nrow(nul) == 2304)
ps <- bind_rows(rd("permutation_by_roi_summary.csv") %>% mutate(N = "187"), rd("permutation_imputed_by_roi_summary.csv") %>% mutate(N = "197")) %>%
  select(region, side, N, median_pr, p_median_pr) %>% pivot_wider(names_from = N, values_from = c(median_pr, p_median_pr)) %>%
  mutate(side = factor(side, levels(d$side)),
         lab = sprintf("median r %s / %s\nperm p %s / %s", f2(median_pr_187), f2(median_pr_197), fp3(p_median_pr_187), fp3(p_median_pr_197)))
dfr <- 187 - 9; rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
lc <- c(`N = 187 Amygdala` = tint("#c0392b", 5), `N = 197 Amygdala` = "#c0392b", `N = 187 Hippocampus` = tint("#f47230", 5), `N = 197 Hippocampus` = "#f47230")
ttl <- "Complete case (N = 187) vs covariates imputed (N = 197): specification curves"
sub0 <- "192 primary specifications per ROI, each analysis ranked on its own. Pale solid = N = 187; dark dashed = N = 197. Dotted = approximate p = .05."
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11.5),
  plot.subtitle = element_text(size = 9, colour = "grey30"), strip.text = element_text(face = "bold", size = 10),
  strip.text.y = element_text(angle = 0), legend.position = "top")
base <- function(g) g + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_line(data = d, aes(rank, r, colour = k, linetype = N), linewidth = .8) +
  geom_text(data = ps, aes(x = 4, y = Inf, label = lab), hjust = 0, vjust = 1.15, size = 2.5, lineheight = .9, colour = "grey15") +
  facet_grid(region ~ side) + scale_colour_manual(values = lc, guide = "none") +
  scale_linetype_manual(values = c(`N = 187` = "solid", `N = 197` = "22"), name = NULL) +
  guides(linetype = guide_legend(override.aes = list(colour = c("grey65", "grey15")))) +
  scale_x_continuous(breaks = c(1, 96, 192)) + scale_y_continuous(labels = f2) +
  labs(x = "Rank (of 192)", y = "Partial r") + th
nullband <- function(a = .5) list(
  geom_ribbon(data = filter(nul, N == "N = 187"), aes(rank, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey85", alpha = a),
  geom_line(data = filter(nul, N == "N = 197"), aes(rank, lo), colour = "grey50", linewidth = .3, linetype = "22"),
  geom_line(data = filter(nul, N == "N = 197"), aes(rank, hi), colour = "grey50", linewidth = .3, linetype = "22"))
cis <- list(geom_ribbon(data = filter(d, N == "N = 187"), aes(rank, ymin = lo, ymax = hi, fill = region), alpha = .14, inherit.aes = FALSE),
            geom_line(data = filter(d, N == "N = 197"), aes(rank, lo, colour = k), linewidth = .3, linetype = "22"),
            geom_line(data = filter(d, N == "N = 197"), aes(rank, hi, colour = k), linewidth = .3, linetype = "22"),
            scale_fill_manual(values = reg_col, guide = "none"))
pl <- "Each panel: median r and permutation p for the median, N = 187 / N = 197 (2,000 shuffles; for N = 197, in every imputation)."

g <- base(ggplot() + nullband()) + labs(title = ttl, subtitle = paste0(sub0, "\nGrey band = middle 95% of permuted curves at N = 187 (dashed outline = N = 197).\n", pl))
ggsave(file.path(out, "K_curves_v1_permutation_bands.png"), g, width = 10, height = 7, dpi = 200, bg = "white")
# superseded by 48 version 07 (Jamie, 2026-12-03: "do 07"); 48 writes the supplement file now
# ggsave(file.path(o, "figure_187_vs_197_curves.png"), g, width = 10, height = 7, dpi = 300, bg = "white")
g <- base(ggplot() + cis) + labs(title = ttl, subtitle = paste0(sub0, "\nShading = 95% CI of each ranked specification at N = 187; thin dashed = the same at N = 197.\n", pl))
ggsave(file.path(out, "K_curves_v2_ci_bands.png"), g, width = 10, height = 7, dpi = 200, bg = "white")
g <- base(ggplot() + nullband(.6) + cis) + labs(title = ttl, subtitle = paste0(sub0,
  "\nColoured shading = 95% CIs (N = 187; thin dashed = N = 197). Grey band = middle 95% of permuted curves (N = 187; dashed outline = N = 197).\n", pl))
ggsave(file.path(out, "K_curves_v3_ci_and_permutation.png"), g, width = 10, height = 7.3, dpi = 200, bg = "white")
cat("45 done\n")
