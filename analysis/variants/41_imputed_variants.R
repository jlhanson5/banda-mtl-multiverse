# 41: ten versions of the complete-case (N = 187) vs imputed (N = 197) specification figure (40).
# Jamie, 2026-12-03: "give 10 versions of imputed spec figures". Same data as 40: the 192 primary
# specifications per ROI at both N, from saved CSVs. Region colours as the main figures. Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; F <- "H_imputed"
vs <- function(g, k, nm, w = 10, h = 7) ggsave(file.path(out, sprintf("%s_v%02d_%s.png", F, k, nm)), g, width = w, height = h, dpi = 200, bg = "white")
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
tint <- function(c, k = 4) vapply(c, function(x) grDevices::colorRampPalette(c("white", x))(10)[k], "")
f2 <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x))
fp3 <- function(p) sub("^0", "", sprintf("%.3f", p))
keys <- c("spec_id", "roi", "head", "cat12", "race", "parent_educ", "puberty", "clinical", "transform", "region", "side")
d <- inner_join(rd("core_multiverse_results.csv") %>% filter(sample == "common", primary) %>% select(all_of(keys), r187 = partial_r, p187 = p),
                rd("primary_imputed_results.csv") %>% select(all_of(keys), r197 = partial_r, p197 = p), by = keys) %>%
  mutate(side = factor(side, c("Left", "Right", "Total")), roi_lab = factor(paste(side, tolower(region)),
         paste(rep(c("Left", "Right", "Total"), 2), rep(c("amygdala", "hippocampus"), each = 3))),
         verdict = factor(case_when(p187 < .05 & p197 < .05 ~ "p < .05 in both", p187 < .05 ~ "N = 187 only",
                                    p197 < .05 ~ "N = 197 only", TRUE ~ "p ≥ .05 in both"),
                          c("p < .05 in both", "N = 197 only", "N = 187 only", "p ≥ .05 in both")))
stopifnot(nrow(d) == 1152)
ps <- bind_rows(rd("permutation_by_roi_summary.csv") %>% mutate(N = "N = 187"),
                rd("permutation_imputed_by_roi_summary.csv") %>% mutate(N = "N = 197")) %>%
  mutate(side = factor(side, c("Left", "Right", "Total")))
dfr <- 187 - 9; rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
lg <- d %>% pivot_longer(c(r187, r197), names_to = "N", values_to = "r") %>%
  mutate(N = ifelse(N == "r187", "N = 187", "N = 197"), p = ifelse(N == "N = 187", p187, p197))
ttl <- "Complete case (N = 187) vs covariates imputed (N = 197)"
sub0 <- "192 primary specifications per ROI. Imputed: race, parental education, puberty for 10 participants (m = 20, Rubin's rules)."
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 11.5), plot.subtitle = element_text(size = 9, colour = "grey30"),
  strip.text = element_text(face = "bold", size = 10), strip.text.y = element_text(angle = 0), legend.position = "top")
xr <- scale_x_continuous(labels = f2); yr <- scale_y_continuous(labels = f2)
ncol <- c(`N = 187` = "grey40", `N = 197` = "black")

# v1: the figure in the supplement (40), unchanged
file.copy(file.path(o, "figure_187_vs_197_by_roi.png"), file.path(out, sprintf("%s_v01_scatter_current.png", F)), overwrite = TRUE)

# v2: difference plot (Bland-Altman): shift in r against the average r
g <- ggplot(d, aes((r187 + r197) / 2, r197 - r187)) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_vline(xintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_point(aes(colour = region, alpha = verdict == "N = 197 only", shape = verdict == "N = 197 only"), size = 1.3) +
  facet_grid(region ~ side) + scale_colour_manual(values = reg_col, guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = .45), guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 4, `FALSE` = 16), labels = c(`TRUE` = "verdict changes (p < .05 at N = 197 only)", `FALSE` = "verdict unchanged"), name = NULL) +
  xr + yr + labs(x = "Average partial r of the two analyses", y = "Change in partial r (N = 197 minus N = 187)", title = ttl,
                 subtitle = paste0(sub0, "\nPoints below zero: the imputed association is stronger. Dotted = approximate p = .05.")) + th
vs(g, 2, "difference_plot")

# v3: ranked spec curves, both N on the same ranking (ranked by N = 187)
d3 <- d %>% group_by(region, side) %>% arrange(r187, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup()
g <- ggplot(d3, aes(rank)) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) + geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_segment(aes(xend = rank, y = r187, yend = r197), colour = "grey60", linewidth = .25) +
  geom_point(aes(y = r187, colour = region), size = .9) +
  geom_point(aes(y = r197), shape = 1, size = 1, colour = "grey15", stroke = .3) +
  facet_grid(region ~ side) + scale_colour_manual(values = reg_col, guide = "none") + yr +
  scale_x_continuous(breaks = c(1, 96, 192)) +
  labs(x = "Specifications ranked by N = 187 partial r", y = "Partial r", title = ttl,
       subtitle = paste0(sub0, "\nFilled = N = 187; open = N = 197, same specification directly above or below. Dotted = approximate p = .05.")) + th
vs(g, 3, "paired_spec_curves")

# v4: summary dumbbells: median r with IQR at each N
s4 <- lg %>% group_by(region, side, N) %>% summarise(m = median(r), lo = quantile(r, .25), hi = quantile(r, .75), .groups = "drop") %>%
  mutate(y = as.numeric(side) + ifelse(N == "N = 187", .12, -.12))
g <- ggplot(s4, aes(m, y)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) + geom_vline(xintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = region, alpha = N), linewidth = 2.2) +
  geom_point(aes(fill = region, shape = N), size = 2.6, colour = "white", stroke = .5) +
  facet_wrap(~ region) + scale_colour_manual(values = reg_col, guide = "none") + scale_fill_manual(values = reg_col, guide = "none") +
  scale_alpha_manual(values = c(`N = 187` = .35, `N = 197` = .7), name = NULL) +
  scale_shape_manual(values = c(`N = 187` = 21, `N = 197` = 23), name = NULL) +
  scale_y_reverse(breaks = 1:3, labels = levels(d$side)) + xr +
  guides(shape = guide_legend(override.aes = list(fill = "grey40", size = 3))) +
  labs(x = "Partial r: median (point) and middle 50% of specifications (bar)", y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nDotted = approximate p = .05.")) + th
vs(g, 4, "median_iqr_dumbbells", h = 4.6)

# v5: bars: % of specifications with p < .05 at each N, permutation p printed
s5 <- lg %>% group_by(region, side, N) %>% summarise(pct = 100 * mean(p < .05), .groups = "drop") %>%
  left_join(ps %>% select(region, side, N, p_median_pr), by = c("region", "side", "N"))
g <- ggplot(s5, aes(side, pct, fill = interaction(N, region))) +
  geom_col(position = position_dodge(.8), width = .75) +
  geom_text(aes(label = paste0(round(pct), "%\nperm p ", fp3(p_median_pr)), group = N), position = position_dodge(.8),
            vjust = -.25, size = 2.6, lineheight = .9, colour = "grey15") +
  facet_wrap(~ region) +
  scale_fill_manual(values = c(`N = 187.Amygdala` = tint("#c0392b", 5), `N = 197.Amygdala` = "#c0392b",
                               `N = 187.Hippocampus` = tint("#f47230", 5), `N = 197.Hippocampus` = "#f47230"),
                    breaks = c("N = 187.Amygdala", "N = 197.Amygdala"), labels = c("N = 187 (pale)", "N = 197 (full)"), name = NULL) +
  scale_y_continuous(limits = c(0, 118), breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Specifications with p < .05", title = ttl,
       subtitle = paste0(sub0, "\nPale = N = 187, full = N = 197; perm p = permutation test of the median.")) + th +
  theme(panel.grid.major.x = element_blank())
vs(g, 5, "pct_sig_bars", h = 5)

# v6: verdict transition: 2 x 2 counts per ROI
s6 <- d %>% mutate(a = ifelse(p187 < .05, "p < .05", "p ≥ .05"), b = ifelse(p197 < .05, "p < .05", "p ≥ .05")) %>%
  count(region, side, a, b) %>% complete(region, side, a, b, fill = list(n = 0)) %>%
  mutate(fill = ifelse(a == "p < .05" & b == "p < .05", reg_col[region], ifelse(a != b, tint(reg_col[region], 3), "grey93")))
g <- ggplot(s6, aes(a, b)) + geom_tile(aes(fill = fill), colour = "white", linewidth = 1.2) +
  geom_text(aes(label = n, colour = ifelse(a == "p < .05" & b == "p < .05" & n > 0, "white", "grey10")), size = 4, fontface = "bold") +
  facet_grid(region ~ side) + scale_fill_identity() + scale_colour_identity() +
  labs(x = "N = 187 (complete case)", y = "N = 197 (imputed)", title = ttl,
       subtitle = paste0(sub0, "\nCounts of the 192 specifications by verdict at each N. Off-diagonal (pale) = verdict changes.")) +
  th + theme(panel.grid = element_blank())
vs(g, 6, "verdict_transitions", w = 8.5, h = 6)

# v7: distributions of partial r at each N (overlaid densities)
g <- ggplot(lg, aes(r)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) + geom_vline(xintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_density(aes(fill = region, alpha = N, linetype = N), colour = "grey20", linewidth = .35, adjust = .8) +
  facet_grid(region ~ side) + scale_fill_manual(values = reg_col, guide = "none") +
  scale_alpha_manual(values = c(`N = 187` = .2, `N = 197` = .55), name = NULL) +
  scale_linetype_manual(values = c(`N = 187` = "dashed", `N = 197` = "solid"), name = NULL) + xr +
  labs(x = "Partial r across the 192 specifications", y = "Density", title = ttl,
       subtitle = paste0(sub0, "\nDashed, pale = N = 187; solid, darker = N = 197. Dotted = approximate p = .05.")) + th +
  theme(axis.text.y = element_blank())
vs(g, 7, "densities")

# v8: each ROI's spec curve ranked separately at each N, overlaid
d8 <- lg %>% group_by(region, side, N) %>% arrange(r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup()
d8 <- d8 %>% mutate(k = paste(N, region))
g <- ggplot(d8, aes(rank, r)) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) + geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_line(aes(colour = k, linetype = N), linewidth = .8) +
  facet_grid(region ~ side) +
  scale_colour_manual(values = c(`N = 187 Amygdala` = tint("#c0392b", 5), `N = 197 Amygdala` = "#c0392b",
                                 `N = 187 Hippocampus` = tint("#f47230", 5), `N = 197 Hippocampus` = "#f47230"), guide = "none") +
  scale_linetype_manual(values = c(`N = 187` = "solid", `N = 197` = "22"), name = NULL) +
  guides(linetype = guide_legend(override.aes = list(colour = c("grey65", "grey15")))) +
  scale_x_continuous(breaks = c(1, 96, 192)) + yr +
  labs(x = "Rank (of 192), each analysis ranked on its own", y = "Partial r", title = ttl,
       subtitle = paste0(sub0, "\nThe two specification curves overlaid: pale solid = N = 187, dark dashed = N = 197. Dotted = approximate p = .05.")) + th
vs(g, 8, "overlaid_curves")
# Jamie, 2026-12-03, picked v08 for the supplement (with the two imputed spec curves): print copy
# superseded by 45 K1 (Jamie, 2026-12-03: "Permutation bands (K1)"); 45 writes this file now
# ggsave(file.path(o, "figure_187_vs_197_curves.png"), g, width = 10, height = 7, dpi = 300, bg = "white")

# v9: slope graph: every specification as a line from N = 187 to N = 197
g <- ggplot(lg, aes(N, r, group = spec_id)) +
  geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_line(aes(colour = ifelse(verdict == "N = 197 only", "chg", as.character(region)), alpha = verdict == "N = 197 only"), linewidth = .3) +
  facet_grid(region ~ side) +
  scale_colour_manual(values = c(reg_col, chg = "grey10"), guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = .9, `FALSE` = .25), guide = "none") +
  scale_x_discrete(expand = expansion(add = .15)) + yr +
  labs(x = NULL, y = "Partial r", title = ttl,
       subtitle = paste0(sub0, "\nOne line per specification. Black = crosses to p < .05 at N = 197; dotted = approximate p = .05.")) + th
vs(g, 9, "slope_graph", w = 9, h = 7)

# v10: p values on a log scale, N = 187 against N = 197
g <- ggplot(d, aes(p187, p197)) +
  annotate("rect", xmin = 0, xmax = .05, ymin = 0, ymax = .05, fill = "grey94") +
  geom_abline(slope = 1, intercept = 0, colour = "grey45", linewidth = .35) +
  geom_vline(xintercept = .05, colour = "grey55", linetype = "dotted") + geom_hline(yintercept = .05, colour = "grey55", linetype = "dotted") +
  geom_point(aes(colour = region, shape = verdict == "N = 197 only"), size = 1.2, alpha = .7) +
  facet_grid(region ~ side) + scale_colour_manual(values = reg_col, guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 4, `FALSE` = 16), labels = c(`TRUE` = "p < .05 at N = 197 only", `FALSE` = "same verdict"), name = NULL) +
  scale_x_log10(breaks = c(.001, .01, .05, .5), labels = c(".001", ".01", ".05", ".5")) +
  scale_y_log10(breaks = c(.001, .01, .05, .5), labels = c(".001", ".01", ".05", ".5")) + coord_equal() +
  labs(x = "p, complete case (N = 187)", y = "p, imputed (N = 197)", title = ttl,
       subtitle = paste0(sub0, "\nLog scale. Shaded = p < .05 in both; below the diagonal = smaller p after imputation.")) + th
vs(g, 10, "pvalue_scatter", h = 7.4)
cat("41 done\n")
