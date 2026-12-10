# 30_supplement_figs.R — redraws three supplementary figures in the main-text colours
# (amygdala #c0392b, hippocampus #f47230). Jamie, 2026-12-03, for the supplement "let's use these to start":
#   08 influence/shape  "but it needs some stats or something?"  -> per-panel stats box
#   09 tail alternatives "but match the red and orange colors"
#   14 STRAIN curve      "But how to mark the different STRAIN domains?" -> score tiles under each curve
# 08 refits only the 6 reference specifications (seconds); 09 and 14 are drawn from saved CSVs.
# Run from the project root.
source("analysis/00_data.R")
source("analysis/helpers/fns.R")
suppressPackageStartupMessages({ library(robustbase); library(splines); library(ggplot2); library(patchwork) })
source("analysis/helpers/paths.R"); rd <- function(f) read.csv(out_path(f))
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
tint <- function(col, k = 5) grDevices::colorRampPalette(c("white", col))(10)[k]
f3 <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x))
fp <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 11.5), plot.subtitle = element_text(size = 9, colour = "grey30"),
  strip.text = element_text(face = "bold", size = 10))

# ---- 08: influence / shape with stats -------------------------------------------------------
ref <- grid %>% filter(head == "eTIV_cov", cat12, race, parent_educ, puberty, !clinical, transform == "raw")
n <- nrow(data_common); pr <- function(t, df) t / sqrt(t^2 + df)
sh <- ref %>% split(.$spec_id) %>% map_dfr(function(s) {
  ps <- prep_spec(s, data_common); d <- ps$d
  f <- reformulate(c("x_z", ps$rhs), response = "y_z")
  lin <- lm(f, data = d); spl <- lm(reformulate(c("ns(x_z, 3)", ps$rhs), response = "y_z"), data = d)
  inf <- cooks.distance(lin) > 4 / n; lin2 <- lm(f, data = d[!inf, ])
  rob <- lmrob(f, data = d, setting = "KS2014")
  c1 <- coef(summary(lin))["x_z", ]; c2 <- coef(summary(lin2))["x_z", ]; c3 <- coef(summary(rob))["x_z", ]
  tibble(region = s$region, side = s$side,
         pr = pr(c1[[3]], lin$df.residual), p = c1[[4]],
         pr_rob = pr(c3[[3]], rob$df.residual), p_rob = c3[[4]],
         n_inf = sum(inf), pr_drop = pr(c2[[3]], lin2$df.residual), p_drop = c2[[4]],
         p_nl = anova(lin, spl)$`Pr(>F)`[2],
         pts = list(tibble(stress = d$stressth, adj_vol = resid(lm(reformulate(ps$rhs, response = "y_z"), data = d)))))
})
# check against the saved 04_influence.R outputs
ck <- rd("influence_cooks.csv") %>% inner_join(sh, by = c("region", "side"))
stopifnot(nrow(ck) == 6, max(abs(ck$pr_all - ck$pr)) < 1e-10, max(abs(ck$pr_drop_infl - ck$pr_drop)) < 1e-10,
          max(abs(rd("influence_shape.csv")$nonlinearity_p - sh$p_nl[order(sh$region, sh$side)])) < 1e-8)
pts <- sh %>% select(region, side, pts) %>% unnest(pts)
qb <- pts %>% group_by(region, side) %>% mutate(q = ntile(stress, 5)) %>% group_by(region, side, q) %>%
  summarise(stress = median(stress), m = mean(adj_vol), se = sd(adj_vol) / sqrt(n()), .groups = "drop")
lab <- sh %>% transmute(region, side, lab = paste0(
  "Linear: r = ", f3(pr), ", ", fp(p), "\n",
  "Robust (MM): r = ", f3(pr_rob), ", ", fp(p_rob), "\n",
  "Without ", n_inf, " influential*: r = ", f3(pr_drop), ", ", fp(p_drop), "\n",
  "Non-linearity (spline vs linear): ", fp(p_nl)))
yl <- range(pts$adj_vol)
g8 <- ggplot(pts, aes(stress, adj_vol)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = .3) +
  geom_point(colour = "grey55", alpha = .45, size = .9) +
  geom_smooth(method = "loess", formula = y ~ x, colour = "grey25", linetype = "dashed", se = FALSE, span = .9, linewidth = .6) +
  geom_smooth(aes(colour = region), method = "lm", formula = y ~ x, se = FALSE, linewidth = .9) +
  geom_errorbar(data = qb, aes(x = stress, ymin = m - se, ymax = m + se, colour = region), inherit.aes = FALSE, width = 4, linewidth = .5) +
  geom_point(data = qb, aes(stress, m, fill = region), inherit.aes = FALSE, shape = 21, colour = "white", size = 2.4, stroke = .4) +
  geom_label(data = lab, aes(x = max(pts$stress), y = yl[2] + .9, label = lab), inherit.aes = FALSE, hjust = 1, vjust = 1,
             size = 2.35, lineheight = .95, linewidth = 0, fill = alpha("white", .85), colour = "grey15") +
  facet_grid(region ~ side) + coord_cartesian(ylim = c(yl[1], yl[2] + .9)) +
  scale_colour_manual(values = reg_col, guide = "none") + scale_fill_manual(values = reg_col, guide = "none") +
  labs(x = "STRAIN total stress severity (raw)", y = "Covariate-adjusted volume (z)",
       title = "Stress and volume in the reference specification: shape and influence",
       subtitle = paste0("Reference specification: eTIV covariate + age, sex, puberty, CAT12 quality, race, parental education. N = 187.\n",
                         "Coloured line = linear fit; dashed = loess; large points = stress-quintile means (±1 SE).\n",
                         "*Influential = Cook's distance > 4/n; that refit drops them. Robust = MM-estimation (robustbase::lmrob).")) +
  th + theme(strip.text.y = element_text(angle = 0), panel.spacing = unit(.8, "lines"))
ggsave(out_path("influence_shape.png"), g8, width = 10, height = 7, dpi = 300, bg = "white")

# ---- 09: tail alternatives as a % significant profile (Jamie, 2026-12-03: "change to that line graph that I
# thought we picked (L_tail_08_pct_sig_profile.png)", "make all the colors match (red or orange)") ----------
alts <- c("raw", "winsor95", "winsor90", "log", "rankit", "tertile", "quintile", "top20")
short <- c(raw = "Raw", winsor95 = "Winsorized\n95th", winsor90 = "Winsorized\n90th", log = "log(x + 1)", rankit = "Rank-based\nnormal",
           tertile = "Tertiles\n(trend)", quintile = "Quintiles\n(trend)", top20 = "Top 20%\nvs rest")
ta <- rd("tail_alternatives_results.csv") %>%
  mutate(region = factor(region, names(reg_col)), side = factor(side, c("Left", "Right", "Total")))
stopifnot(all(count(ta, region, stress_version)$n == 288), all(count(ta, region, side, stress_version)$n == 96))
m9 <- ta %>% group_by(region, side, stress_version) %>% summarise(pct = 100 * mean(p < .05), .groups = "drop") %>%
  mutate(x = factor(short[stress_version], short[alts]))
g9 <- ggplot(m9, aes(x, pct, group = side, colour = region)) +
  annotate("rect", xmin = .5, xmax = 1.5, ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_line(aes(linetype = side), linewidth = .55) + geom_point(aes(shape = side), size = 2.3) +
  facet_wrap(~ region, ncol = 1) + scale_colour_manual(values = reg_col, guide = "none") +
  scale_linetype_manual(values = c(Left = "solid", Right = "dashed", Total = "dotdash"), name = NULL) +
  scale_shape_manual(values = c(Left = 16, Right = 17, Total = 15), name = NULL) +
  guides(linetype = guide_legend(override.aes = list(colour = "grey35")), shape = guide_legend(override.aes = list(colour = "grey35"))) +
  scale_y_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Specifications with p < .05 (of 96)",
       title = "Does the result depend on how the high-stress tail is handled?",
       subtitle = "Share of specifications (head size × covariates × diagnostic group) with p < .05, by way of scaling stress and ROI. N = 187.\nShaded = raw stress (the reference).") +
  th + theme(legend.position = "top", strip.text = element_text(face = "bold", size = 10.5))
ggsave(out_path("tail_alternatives.png"), g9, width = 9, height = 6.2, dpi = 300, bg = "white")

# ---- 14: STRAIN curve with score tiles ------------------------------------------------------
res <- rd("strain_expanded_results.csv"); nc <- rd("strain_expanded_null_curve.csv"); po <- rd("strain_expanded_permutation.csv")
fam_lev <- c("Core", "Life domain", "Characteristic")
ord <- res %>% distinct(family, label) %>% mutate(family = factor(family, fam_lev)) %>% arrange(family, label)
ord$label <- factor(ord$label, c("Total", "Acute", "Chronic", setdiff(ord$label, c("Total", "Acute", "Chronic"))))
ord <- arrange(ord, family, label)
nfam <- table(ord$family)
curve14 <- function(rg) {
  col <- reg_col[[rg]]; tc <- c(fdr = col, p = tint(col), ns = "grey65")
  cv <- res %>% filter(region == rg) %>% arrange(partial_r) %>% mutate(rank = row_number(),
          tier = factor(ifelse(p_fdr < .05, "fdr", ifelse(p < .05, "p", "ns")), names(tc)))
  stopifnot(nrow(cv) == 108)
  ncr <- filter(nc, region == rg); q <- filter(po, region == rg)
  g1 <- ggplot(cv, aes(rank, partial_r)) +
    geom_ribbon(data = ncr, aes(rank, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey80", alpha = .35) +
    geom_hline(yintercept = 0, colour = "grey45", linewidth = .3) +
    geom_hline(yintercept = q$median_pr, colour = col, linetype = "dashed", linewidth = .6) +
    geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = tier), linewidth = .3, alpha = .45) +
    geom_point(aes(colour = tier, shape = metric), size = 1.5) +
    annotate("text", x = 2, y = .27, hjust = 0, vjust = 1, size = 2.7, lineheight = .95, colour = "grey15",
             label = sprintf("median r = %s (perm %s)\n%d of 108 p < .05 (perm %s); %d FDR",
                             f3(q$median_pr), fp(q$p_median_pr), q$n_sig_neg, fp(q$p_n_sig_neg), sum(cv$tier == "fdr"))) +
    scale_colour_manual(values = tc, guide = "none", drop = FALSE) +
    scale_shape_manual(values = c(Severity = 16, Count = 1), name = NULL) +
    scale_x_continuous(expand = expansion(add = 1)) + coord_cartesian(ylim = c(-.42, .27)) +
    labs(title = rg, x = NULL, y = if (rg == "Amygdala") "Partial r (95% CI)" else NULL) + th +
    theme(axis.text.x = element_blank(), legend.position = if (rg == "Amygdala") c(.85, .1) else "none",
          legend.background = element_rect(fill = "white", colour = NA), legend.key.size = unit(.8, "lines"))
  tl <- cv %>% mutate(row = factor(label, rev(levels(ord$label))))
  g2 <- ggplot(tl, aes(rank, row, fill = tier)) + geom_tile(width = 1, height = .78) +
    geom_hline(yintercept = cumsum(rev(nfam))[1:2] + .5, colour = "grey55", linewidth = .3) +
    scale_fill_manual(values = replace(tc, "ns", "grey75"), guide = "none", drop = FALSE) +
    scale_x_continuous(breaks = c(1, 54, 108), expand = expansion(add = 1)) + scale_y_discrete(drop = FALSE) +
    labs(x = "Models ranked by partial r (of 108)", y = NULL) + th +
    theme(panel.grid = element_blank(), axis.text.y = if (rg == "Amygdala") element_text(size = 7.5) else element_blank())
  list(g1, g2)
}
pl <- c(curve14("Amygdala"), curve14("Hippocampus"))
g14 <- wrap_plots(pl[c(1, 3, 2, 4)], ncol = 2, heights = c(2, 1.9)) + plot_annotation(
  title = "Expanded STRAIN analysis: ranked results vs. what chance produces",
  subtitle = paste0("108 models per region (18 STRAIN scores × count/severity × left, right, total). N = 187. Vertical lines = 95% CIs.\n",
                    "Full colour = survives FDR (q < .05, 108 models per region); pale = p < .05 only; grey = p ≥ .05. Dashed = observed median.\n",
                    "Grey band = 95% of ranked curves from 2,000 joint permutations. Below: which STRAIN score each model uses (core, then life domains, then characteristics)."),
  theme = th)
ggsave(out_path("strain_expanded_curve.png"), g14, width = 11, height = 8, dpi = 300, bg = "white")
# ---- 07: laterality in region colours (was blue/red); non-significant = pale region tint, not grey
# (Jamie, 2026-12-03: "make all the colors match (red or orange)") ---------------------------------------
lt <- rd("laterality_tests.csv") %>% group_by(region) %>% arrange(diff_beta, .by_group = TRUE) %>%
  mutate(rank = row_number(), key = ifelse(p < .05, region, paste0(region, "_ns"))) %>% ungroup()
stopifnot(all(count(lt, region)$n == 192))
ls_ <- lt %>% group_by(region) %>% summarise(lab = sprintf("%d of 192 p < .05; median difference = %s", sum(p < .05), f3(median(diff_beta))))
g7 <- ggplot(lt, aes(rank, diff_beta)) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_linerange(aes(ymin = ci_low, ymax = ci_high, colour = key), linewidth = .25, alpha = .45) +
  geom_point(aes(colour = key), size = .85) +
  geom_text(data = ls_, aes(x = 3, y = .19, label = lab), hjust = 0, size = 3, colour = "grey15") +
  facet_wrap(~ region) +
  scale_colour_manual(values = c(reg_col, Amygdala_ns = tint(reg_col[["Amygdala"]], 5), Hippocampus_ns = tint(reg_col[["Hippocampus"]], 5)), guide = "none") +
  scale_x_continuous(breaks = c(1, 96, 192)) +
  labs(x = "Specifications ranked by the difference (192 per region)", y = "β left − β right (95% CI)",
       title = "Do left and right differ in their association with stress?",
       subtitle = "Each point: one head-size × covariate specification; the hemisphere × stress test (left minus right volume regressed on stress). N = 187.\nFull colour = left and right differ at p < .05; pale = p ≥ .05. Negative = stronger association on the left.") +
  th
ggsave(out_path("laterality_differences.png"), g7, width = 9, height = 5, dpi = 300, bg = "white")
cat("39 done\n")
