# 46: ten new options for the tail-handling supplementary figure, each from a different angle (not just
# another way to draw the 288-spec distributions). Jamie, 2026-12-03: "Keep trying, I didn't like any of
# those. Give me 10 options" (asked: tail figure). Data: tail_alternatives_results.csv (8 methods x 288
# specs per region, N = 187); L6 also reads the stress scores (00_data.R). Run from the project root.
source("analysis/00_data.R")
source("analysis/fns.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; F <- "L_tail"
vs <- function(g, k, nm, w = 9.5, h = 6) ggsave(file.path(out, sprintf("%s_%02d_%s.png", F, k, nm)), g, width = w, height = h, dpi = 200, bg = "white")
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
tint <- function(c, k) unname(vapply(c, function(x) grDevices::colorRampPalette(c("white", x))(10)[k], ""))
f2 <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x))
alts <- c("raw", "winsor95", "winsor90", "log", "rankit", "tertile", "quintile", "top20")
lab <- c(raw = "Raw (reference)", winsor95 = "Winsorized 95th", winsor90 = "Winsorized 90th", log = "log(x + 1)",
         rankit = "Rank-based normal", tertile = "Tertiles (trend)", quintile = "Quintiles (trend)", top20 = "Top 20% vs rest")
short <- c(raw = "Raw", winsor95 = "Wins. 95", winsor90 = "Wins. 90", log = "Log", rankit = "Rank", tertile = "Tertiles",
           quintile = "Quintiles", top20 = "Top 20%")
ta <- rd("tail_alternatives_results.csv") %>%
  mutate(m = factor(stress_version, alts), ml = factor(lab[stress_version], lab[alts]), side = factor(side, c("Left", "Right", "Total")),
         region = factor(region, names(reg_col)), sig = p < .05)
stopifnot(all(count(ta, region, stress_version)$n == 288))
ref <- ta %>% filter(head == "eTIV_cov", cat12, race, parent_educ, puberty, !clinical)
stopifnot(nrow(ref) == 48)
dfr <- 187 - 9; rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
ttl <- "Does the result depend on how the high-stress tail is handled?"
spec288 <- "288 specifications per region (ROI × head size × covariates × diagnostic group)"
refspec <- "Reference specification: eTIV covariate + age, sex, puberty, CAT12 quality, race, parental education."
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11.5),
  plot.subtitle = element_text(size = 9, colour = "grey30"), strip.text = element_text(face = "bold", size = 10),
  strip.text.y = element_text(angle = 0), legend.position = "top")
refs_v <- list(geom_vline(xintercept = 0, colour = "grey45", linewidth = .35), geom_vline(xintercept = -rc, colour = "grey55", linetype = "dotted", linewidth = .45))
xs <- scale_x_continuous(breaks = c(-.3, -.2, -.1, 0, .1), labels = c("-.3", "-.2", "-.1", "0", ".1"))
key <- function(d) ifelse(d$sig, as.character(d$region), "ns")
pal <- c(reg_col, ns = "grey65")

# 01: forest plot of the reference specification, laid out like main-text Figure 4
r1 <- ref %>% mutate(key = key(.), y = factor(lab[stress_version], rev(lab[alts])))
g <- ggplot(r1, aes(partial_r, y)) + refs_v +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7.5, ymax = 8.5, fill = "grey95") +
  geom_linerange(aes(xmin = pr_ci_low, xmax = pr_ci_high, colour = key), linewidth = .7) +
  geom_point(aes(fill = key), shape = 21, size = 2.6, colour = "white", stroke = .4) +
  facet_grid(region ~ side) + scale_colour_manual(values = pal, guide = "none") + scale_fill_manual(values = pal, guide = "none") + xs +
  labs(x = "Partial r (95% CI)", y = NULL, title = ttl,
       subtitle = paste0("One model per cell: ", refspec, " N = 187.\nColoured = p < .05; grey = p ≥ .05. Shaded row = raw stress. Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_line(colour = "grey93"), panel.spacing = unit(.9, "lines"))
vs(g, 1, "forest_reference_spec_fig4_style", h = 6.2)

# 02: same forest, compact: one panel per region, left/right/total offset within each method (shape = ROI)
r2 <- r1 %>% mutate(yy = as.numeric(y) + c(.22, 0, -.22)[as.numeric(side)])
g <- ggplot(r2, aes(partial_r, yy)) + refs_v +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7.5, ymax = 8.5, fill = "grey95") +
  geom_linerange(aes(xmin = pr_ci_low, xmax = pr_ci_high, colour = key), linewidth = .55) +
  geom_point(aes(fill = key, shape = side), size = 2.2, colour = "white", stroke = .4) +
  facet_wrap(~ region) + scale_colour_manual(values = pal, guide = "none") + scale_fill_manual(values = pal, guide = "none") +
  scale_shape_manual(values = c(Left = 21, Right = 24, Total = 22), name = "ROI") +
  guides(shape = guide_legend(override.aes = list(fill = "grey40", size = 3))) +
  scale_y_continuous(breaks = 1:8, labels = levels(r1$y), expand = expansion(add = .5)) + xs +
  labs(x = "Partial r (95% CI)", y = NULL, title = ttl,
       subtitle = paste0("One model per point: ", refspec, " N = 187.\nColoured = p < .05; grey = p ≥ .05. Shaded row = raw stress.")) +
  th + theme(panel.grid.major.y = element_blank())
vs(g, 2, "forest_reference_spec_compact", h = 5.8)

# 03: what each method does to stress (raw score on x, the version entered in the model on y), with the result
st <- data_common$stressth
tr <- bind_rows(lapply(alts, function(a) data.frame(m = a, raw = st, v = transform_stress(st, a)))) %>%
  group_by(m) %>% mutate(vz = (v - min(v)) / (max(v) - min(v))) %>% ungroup() %>% mutate(ml = factor(lab[m], lab[alts]))
med <- ta %>% group_by(stress_version, region) %>% summarise(md = median(partial_r), pct = 100 * mean(sig), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = region, values_from = c(md, pct)) %>% mutate(ml = factor(lab[stress_version], lab[alts]),
  t = sprintf("Amygdala %s (%.0f%%)\nHippocampus %s (%.0f%%)", f2(md_Amygdala), pct_Amygdala, f2(md_Hippocampus), pct_Hippocampus))
g <- ggplot(tr, aes(raw, vz)) + geom_step(data = ~ arrange(.x, raw), colour = "grey35", linewidth = .5, direction = "hv") +
  geom_rug(data = filter(tr, m == "raw"), aes(x = raw), inherit.aes = FALSE, sides = "b", alpha = .3, length = unit(.04, "npc")) +
  geom_text(data = med, aes(x = max(st), y = .03, label = t), hjust = 1, vjust = 0, size = 2.4, lineheight = .9, colour = "grey15", inherit.aes = FALSE) +
  facet_wrap(~ ml, nrow = 2) + scale_y_continuous(breaks = c(0, 1), labels = c("min", "max"), limits = c(0, 1.02)) +
  labs(x = "STRAIN total stress severity (raw)", y = "Stress as entered in the model (rescaled)", title = ttl,
       subtitle = paste0("Each panel: how a method re-scores stress (line), and what it does to the result: median partial r across\n", spec288, " (and % with p < .05). Rug = participants' raw scores. N = 187.")) + th
vs(g, 3, "what_each_method_does", w = 10.5, h = 5.6)

# 04: spec curve with method tiles (Figure 1 style): all 8 x 288 specs per region ranked together
d4 <- ta %>% group_by(region) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>% mutate(key = key(.))
mk4 <- function(rg) {
  dd <- filter(d4, region == rg); col <- reg_col[[rg]]
  g1 <- ggplot(dd, aes(rank, partial_r)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .3) +
    geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted") + geom_point(aes(colour = key), size = .45) +
    scale_colour_manual(values = pal, guide = "none") + scale_y_continuous(labels = f2) +
    labs(title = rg, x = NULL, y = if (rg == "Amygdala") "Partial r" else NULL) + th + theme(axis.text.x = element_blank())
  g2 <- ggplot(dd, aes(rank, factor(lab[stress_version], rev(lab[alts])), fill = key)) + geom_tile(width = 1, height = .75) +
    scale_fill_manual(values = replace(pal, "ns", "grey78"), guide = "none") + scale_x_continuous(breaks = c(1, 1152, 2304)) +
    labs(x = "Rank (of 2,304)", y = NULL) + th + theme(panel.grid = element_blank(), axis.text.y = if (rg == "Amygdala") element_text(size = 8) else element_blank())
  list(g1, g2)
}
p4 <- c(mk4("Amygdala"), mk4("Hippocampus"))
g <- wrap_plots(p4[c(1, 3, 2, 4)], ncol = 2, heights = c(2, 1.3)) + plot_annotation(title = ttl,
  subtitle = paste0("All 8 methods × ", spec288, ", ranked together (2,304 models per region). N = 187.\nColoured = p < .05; grey = p ≥ .05. Below: which method each model used. Dotted = approximate p = .05."), theme = th)
vs(g, 4, "spec_curve_method_tiles", w = 11, h = 6.4)

# 05: Cleveland dot plot of median partial r per ROI, methods on y, raw as a reference line
m5 <- ta %>% group_by(region, side, stress_version) %>% summarise(md = median(partial_r), pct = 100 * mean(sig), .groups = "drop") %>%
  mutate(y = factor(lab[stress_version], rev(lab[alts])))
rr <- filter(m5, stress_version == "raw")
g <- ggplot(m5, aes(md, y)) + refs_v +
  geom_vline(data = rr, aes(xintercept = md, colour = region), linewidth = .5, alpha = .6) +
  geom_segment(aes(x = 0, xend = md, yend = y), colour = "grey88", linewidth = .4) +
  geom_point(aes(colour = region), size = 2.6) +
  facet_grid(region ~ side) + scale_colour_manual(values = reg_col, guide = "none") +
  scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0")) +
  labs(x = "Median partial r across 96 specifications", y = NULL, title = ttl,
       subtitle = paste0("Median partial r for each method and ROI (96 specifications each: head size × covariates × diagnostic group). N = 187.\nVertical coloured line = raw stress. Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_blank(), panel.spacing = unit(.8, "lines"))
vs(g, 5, "cleveland_medians_by_roi", h = 5.6)

# 06: change from raw in median partial r, diverging bars (left = stronger than raw, right = weaker)
m6 <- m5 %>% group_by(region, side) %>% mutate(dl = md - md[stress_version == "raw"]) %>% ungroup() %>% filter(stress_version != "raw") %>%
  mutate(dir = ifelse(dl < 0, as.character(region), "weaker"))
g <- ggplot(m6, aes(dl, y)) + geom_vline(xintercept = 0, colour = "grey30", linewidth = .4) +
  geom_col(aes(fill = dir), width = .65) +
  geom_text(aes(label = sub("^-\\.00$", ".00", f2(dl)), hjust = ifelse(dl < 0, 1.15, -.15)), size = 2.4, colour = "grey25") +
  facet_grid(region ~ side) + scale_fill_manual(values = c(reg_col, weaker = "grey70"), guide = "none") +
  scale_x_continuous(labels = f2, expand = expansion(mult = .25)) +
  labs(x = "Change in median partial r from raw stress", y = NULL, title = ttl,
       subtitle = "Each bar: a method's median partial r minus raw stress's (96 specifications per ROI). N = 187.\nColoured, left = stronger association than raw; grey, right = weaker.") +
  th + theme(panel.grid.major.y = element_blank(), panel.spacing = unit(.8, "lines"))
vs(g, 6, "change_from_raw_bars", h = 5.6)

# 07: slope chart: raw -> each method, one line per ROI, small multiples per method
m7 <- m5 %>% group_by(region, side) %>% mutate(raw_md = md[stress_version == "raw"]) %>% ungroup() %>% filter(stress_version != "raw") %>%
  mutate(ml = factor(lab[stress_version], lab[alts][-1])) %>%
  tidyr::pivot_longer(c(raw_md, md), names_to = "w", values_to = "v") %>% mutate(w = factor(ifelse(w == "raw_md", "Raw", "Method"), c("Raw", "Method")))
g <- ggplot(m7, aes(w, v, group = interaction(region, side), colour = region)) +
  geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_line(aes(linetype = side), linewidth = .6) + geom_point(size = 1.4) +
  facet_wrap(~ ml, nrow = 1) + scale_colour_manual(values = reg_col, name = NULL) +
  scale_linetype_manual(values = c(Left = "solid", Right = "dashed", Total = "dotdash"), name = NULL) +
  scale_y_continuous(labels = f2) + scale_x_discrete(expand = expansion(add = .25)) +
  labs(x = NULL, y = "Median partial r (96 specifications)", title = ttl,
       subtitle = "Each line: one ROI, from its median partial r with raw stress (left) to the median with the method in the panel title (right). N = 187.\nDotted = approximate p = .05.") +
  th + theme(strip.text = element_text(size = 8.5))
vs(g, 7, "slope_from_raw", w = 11.5, h = 4.8)

# 08: share of specifications at p < .05, dot-and-line per ROI (methods across x), raw marked
g <- ggplot(m5 %>% mutate(x = factor(short[stress_version], short[alts])), aes(x, pct, group = side, colour = region)) +
  annotate("rect", xmin = .5, xmax = 1.5, ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_line(aes(linetype = side), linewidth = .5) + geom_point(aes(shape = side), size = 2.2) +
  facet_wrap(~ region, ncol = 1) + scale_colour_manual(values = reg_col, guide = "none") +
  scale_linetype_manual(values = c(Left = "solid", Right = "dashed", Total = "dotdash"), name = NULL) +
  scale_shape_manual(values = c(Left = 16, Right = 17, Total = 15), name = NULL) +
  scale_y_continuous(limits = c(0, 100), labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Specifications with p < .05 (of 96)", title = ttl,
       subtitle = "Share of specifications (head size × covariates × diagnostic group) with p < .05, by method and ROI. N = 187. Shaded = raw stress.") + th
vs(g, 8, "pct_sig_profile", w = 9, h = 6)

# 09: ridgelines: distribution of partial r per method, stacked, raw outlined on every row
d9 <- ta %>% mutate(y = factor(lab[stress_version], rev(lab[alts])))
dens <- d9 %>% group_by(region, y, stress_version) %>% group_modify(~ { dd <- density(.x$partial_r, adjust = .9, n = 256); data.frame(x = dd$x, dy = dd$y) }) %>%
  group_by(region) %>% mutate(dy = dy / max(dy) * 1.6) %>% ungroup()
rawd <- dens %>% filter(stress_version == "raw") %>% select(region, x, rdy = dy)
dens2 <- dens %>% mutate(yb = as.numeric(y))
rawrows <- dens2 %>% distinct(region, y, yb) %>% inner_join(rawd, by = "region", relationship = "many-to-many")
g <- ggplot() + refs_v +
  geom_ribbon(data = dens2, aes(x, ymin = yb, ymax = yb + dy, group = y, fill = region, alpha = stress_version == "raw"), colour = "white", linewidth = .3) +
  geom_line(data = rawrows, aes(x, yb + rdy, group = y), colour = "grey20", linewidth = .25, linetype = "22") +
  facet_wrap(~ region) + scale_fill_manual(values = reg_col, guide = "none") + scale_alpha_manual(values = c(`TRUE` = .85, `FALSE` = .45), guide = "none") +
  scale_y_continuous(breaks = 1:8, labels = levels(d9$y), expand = expansion(add = c(.1, 1.2))) + xs +
  labs(x = "Partial r", y = NULL, title = ttl,
       subtitle = paste0("Distribution of partial r across ", spec288, ". N = 187.\nDashed outline on every row = raw stress, for comparison. Dotted vertical = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_blank())
vs(g, 9, "ridgelines_raw_outline", h = 6.4)

# 10: one-glance summary table as a figure: per method, median r and % p < .05 for each region, with tiny range bars
m10 <- ta %>% group_by(region, stress_version) %>% summarise(md = median(partial_r), lo = quantile(partial_r, .1), hi = quantile(partial_r, .9),
  pct = 100 * mean(sig), .groups = "drop") %>% mutate(y = factor(lab[stress_version], rev(lab[alts])))
bar <- ggplot(m10, aes(md, y)) + refs_v +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7.5, ymax = 8.5, fill = "grey95") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = region), linewidth = 1.6, alpha = .4) +
  geom_point(aes(colour = region), size = 2.6) + facet_wrap(~ region) +
  scale_colour_manual(values = reg_col, guide = "none") + scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0")) +
  labs(x = "Partial r: median (point), 10th to 90th percentile (bar)", y = NULL) + th + theme(panel.grid.major.y = element_blank())
tab <- ggplot(m10, aes(region, y)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7.5, ymax = 8.5, fill = "grey95") +
  geom_text(aes(label = sprintf("%.0f%%", pct), colour = region), size = 3.4, fontface = "bold") +
  scale_colour_manual(values = reg_col, guide = "none") + scale_x_discrete(labels = c("Amyg.", "Hippo."), position = "top") +
  labs(x = "p < .05", y = NULL) + th + theme(panel.grid = element_blank(), axis.text.y = element_blank(), axis.title.x.top = element_text(size = 9))
g <- (bar | tab) + plot_layout(widths = c(5, 1)) + plot_annotation(title = ttl,
  subtitle = paste0("Each row: one way of scaling stress, across ", spec288, ". N = 187. Shaded row = raw stress."), theme = th)
vs(g, 10, "summary_with_pct_column", h = 4.8)
cat("46 done\n")
