# 25b: variants of 05 flow diagram, 06 permutation null, 07 laterality, 08 influence.
source("analysis/variants/vhelpers.R")
source("analysis/00_data.R"); source("analysis/fns.R")

# ---------------- 05 flow ---------------------------------------------------------------
F <- "05_flow_diagram"
fc <- rd("flow_counts.csv") %>% mutate(i = row_number())
g <- table(data_common$phenotype)
why <- c(NA, "unusable / missing MRI", "no STRAIN or demographics", "no demographics record",
         "parental education missing", "no T1 puberty")
fc$why <- why
box <- function(x, y, lab, w = 2.6, h = .55, fill = "white", lc = "grey25", size = 3)
  list(annotate("rect", xmin = x - w/2, xmax = x + w/2, ymin = y - h, ymax = y + h, fill = fill, colour = lc),
       annotate("text", x = x, y = y, label = lab, size = size, lineheight = .95))
arr <- function(x, y, xe, ye) annotate("segment", x = x, y = y, xend = xe, yend = ye, colour = "grey30",
                                       arrow = arrow(length = unit(2, "mm"), type = "closed"))
# v1: compact vertical, exclusions as text beside arrows
p <- ggplot() + xlim(-2, 4) + ylim(-.8, 11) + theme_void() + labs(title = "Participant flow") +
  theme(plot.title = element_text(face = "bold"))
for (k in 1:6) { y <- 12 - 2 * k; p <- p + box(0, y, sprintf("%s\nN = %d", fc$step[k], fc$n[k]),
                                               fill = if (k == 6) "grey92" else "white")
  if (k < 6) p <- p + arr(0, y - .55, 0, y - 1.45) +
    annotate("text", x = .2, y = y - 1, label = sprintf("−%d  %s", fc$excluded[k + 1], why[k + 1]),
             hjust = 0, size = 2.8, colour = "grey30") }
vsave(p, F, 1, "compact_vertical", w = 6, h = 7)
# v2: horizontal left-to-right
wrap <- function(x, w = 14) sapply(x, function(z) paste(strwrap(z, w), collapse = "\n"))
p <- ggplot() + xlim(-1.5, 17) + ylim(-2.4, 1.5) + theme_void() + labs(title = "Participant flow") +
  theme(plot.title = element_text(face = "bold"))
for (k in 1:6) { x <- (k - 1) * 3.1; p <- p + box(x, .5, sprintf("%s\nN = %d", wrap(fc$step[k]), fc$n[k]),
                                                  w = 2.5, h = .8, size = 3, fill = if (k == 6) "grey92" else "white")
  if (k < 6) p <- p + arr(x + 1.25, .5, x + 1.85, .5) +
    annotate("text", x = x + 1.55, y = -1.1, label = sprintf("−%d\n%s", fc$excluded[k + 1], wrap(why[k + 1], 12)),
             size = 2.8, colour = "grey30", lineheight = .9) }
vsave(p, F, 2, "horizontal", w = 11, h = 3.6)
# v3: waterfall bars
w <- fc %>% mutate(step = factor(step, step))
p <- ggplot(w, aes(step, n)) + geom_col(fill = c(rep("grey70", 5), "grey25"), width = .65) +
  geom_text(aes(label = n), vjust = -.4, size = 3.2) +
  geom_text(data = w[-1, ], aes(label = sprintf("−%d", excluded), y = n + excluded / 2 + 20), colour = "#c0392b", size = 3) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) + scale_y_continuous(limits = c(0, 240), expand = c(0, 0)) +
  labs(title = "Participants retained at each step", subtitle = "Red = number lost at that step.", x = NULL, y = "N") +
  th() + theme(panel.grid.major.x = element_blank())
vsave(p, F, 3, "waterfall", w = 8, h = 4.5)
# v4: start/end boxes with one exclusion list
lst <- paste(sprintf("• %d  %s", fc$excluded[-1], why[-1]), collapse = "\n")
p <- ggplot() + xlim(-2, 6) + ylim(-1, 7) + theme_void() + labs(title = "Participant flow") +
  theme(plot.title = element_text(face = "bold")) +
  box(0, 6, sprintf("Enrolled in BANDA\nN = %d", fc$n[1])) + arr(0, 5.45, 0, 1.6) +
  box(0, 1, sprintf("Analytic sample\nN = %d\nControl %d · Anxiety %d · Depression %d", fc$n[6], g[["Control"]], g[["Anxiety"]], g[["Depression"]]),
      w = 3.4, h = .6, fill = "grey92") +
  arr(0, 3.5, 1.6, 3.5) +
  annotate("rect", xmin = 1.6, xmax = 5.6, ymin = 2.2, ymax = 4.8, fill = "grey97", colour = "grey45") +
  annotate("text", x = 1.75, y = 3.5, hjust = 0, label = sprintf("Excluded: n = %d\n%s", fc$n[1] - fc$n[6], lst), size = 2.8, lineheight = 1.05)
vsave(p, F, 4, "single_exclusion_box", w = 7.5, h = 5)
# v5: vertical with final group bar
grp <- tibble(group = names(g), n = as.integer(g)) %>% mutate(group = factor(group, c("Control", "Anxiety", "Depression")))
pa <- ggplot() + xlim(-2, 4.2) + ylim(-.8, 11) + theme_void() + labs(title = "Participant flow") + theme(plot.title = element_text(face = "bold"))
for (k in 1:6) { y <- 12 - 2 * k; pa <- pa + box(0, y, sprintf("%s\nN = %d", fc$step[k], fc$n[k]), fill = if (k == 6) "grey92" else "white")
  if (k < 6) pa <- pa + arr(0, y - .55, 0, y - 1.45) + arr(0, y - 1, 1.5, y - 1) +
    annotate("text", x = 1.6, y = y - 1, label = sprintf("Excluded %d: %s", fc$excluded[k + 1], why[k + 1]), hjust = 0, size = 2.6) }
pb <- ggplot(grp, aes(n, group)) + geom_col(fill = "grey40", width = .6) + geom_text(aes(label = n), hjust = -.3, size = 3) +
  scale_x_continuous(limits = c(0, 80)) + labs(title = "Analytic sample by group", x = "N", y = NULL) + th(9)
vsave(pa + pb + plot_layout(widths = c(3, 1)), F, 5, "with_group_bars", w = 10, h = 6.5)

# ---------------- 06 permutation null -----------------------------------------------------
F <- "06_permutation_null"
ns <- rd("permutation_null_stats.csv"); ps <- rd("permutation_test_summary.csv")
lab6 <- c(median_pr = "Median partial r", n_sig_neg = "# specs negative, p < .05", n_neg = "# specs negative")
nl <- ns %>% pivot_longer(c(median_pr, n_sig_neg, n_neg), names_to = "stat") %>% mutate(stat = factor(lab6[stat], lab6))
ob <- ps %>% select(region, median_pr, n_sig_neg, n_neg, p_median_pr, p_n_sig_neg, p_n_neg) %>%
  pivot_longer(c(median_pr, n_sig_neg, n_neg), names_to = "stat") %>%
  mutate(p = case_when(stat == "median_pr" ~ p_median_pr, stat == "n_sig_neg" ~ p_n_sig_neg, TRUE ~ p_n_neg),
         stat = factor(lab6[stat], lab6))
# v1: median only, both regions
m1 <- nl %>% filter(stat == "Median partial r"); o1 <- ob %>% filter(stat == "Median partial r")
p <- ggplot(m1, aes(value)) + geom_histogram(bins = 50, fill = "grey75", colour = "white", linewidth = .15) +
  geom_vline(data = o1, aes(xintercept = value, colour = region), linewidth = 1) +
  geom_text(data = o1, aes(value, Inf, label = sprintf("observed %.3f\nperm p = %.3f", value, p)), vjust = 1.3, hjust = -.05, size = 2.9) +
  facet_wrap(~ region) + scale_colour_manual(values = col, guide = "none") +
  labs(title = "Median partial r vs. 2,000 permutations", x = "Median partial r across 576 specifications", y = "Permutations") + th()
vsave(p, F, 1, "median_only", h = 4)
# v2: densities with shaded tail
p <- ggplot(m1, aes(value)) + geom_density(fill = "grey85", colour = "grey40") +
  geom_area(data = m1 %>% group_by(region) %>% group_modify(~ { dd <- density(.x$value); tibble(value = dd$x, y = dd$y) }) %>%
              left_join(o1 %>% select(region, obs = value), by = "region") %>% filter(value <= obs),
            aes(value, y, fill = region), alpha = .7) +
  geom_vline(data = o1, aes(xintercept = value, colour = region), linewidth = .9) +
  facet_wrap(~ region) + scale_fill_manual(values = col, guide = "none") + scale_colour_manual(values = col, guide = "none") +
  labs(title = "How often chance gives a median r this negative", subtitle = "Shaded = permutations at least as extreme as observed (= permutation p).",
       x = "Median partial r", y = "Density") + th()
vsave(p, F, 2, "density_tail", h = 4)
# v3: ECDFs
p <- ggplot(nl, aes(value)) + stat_ecdf(colour = "grey40") +
  geom_vline(data = ob, aes(xintercept = value, colour = region), linewidth = .9) +
  facet_grid(region ~ stat, scales = "free_x") + scale_colour_manual(values = col, guide = "none") +
  labs(title = "Cumulative permutation distributions with observed values", x = NULL, y = "Cumulative proportion of permutations") + th(9)
vsave(p, F, 3, "ecdf", h = 5)
# v4: standardized distance from the null (z)
z <- nl %>% group_by(region, stat) %>% summarise(mu = mean(value), s = sd(value), .groups = "drop") %>%
  left_join(ob, by = c("region", "stat")) %>% mutate(z = (value - mu) / s * ifelse(grepl("Median", stat), -1, 1))
p <- ggplot(z, aes(z, stat, colour = region)) + geom_vline(xintercept = c(0, 1.645), colour = "grey50", linetype = c("solid", "22")[c(1, 2)]) +
  geom_point(size = 3.5, position = position_dodge(width = .4)) +
  geom_text(aes(label = sprintf("p = %.3f", p)), position = position_dodge(width = .4), vjust = -1.1, size = 2.7, show.legend = FALSE) +
  scale_colour_manual(values = col, name = NULL) +
  labs(title = "Observed results in standard deviations from the permutation null",
       subtitle = "Positive = in the direction of the hypothesis. Dashed = one-sided 5% cut-off for a normal null.", x = "z (observed vs null)", y = NULL) + th()
vsave(p, F, 4, "z_distance", w = 8, h = 3.8)
# v5: observed vs null 95% range bars
r5 <- nl %>% group_by(region, stat) %>% summarise(lo = quantile(value, .025), hi = quantile(value, .975), .groups = "drop") %>% left_join(ob, by = c("region", "stat"))
p <- ggplot(r5, aes(y = region)) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 4, colour = "grey85") +
  geom_point(aes(value, colour = region), size = 3.5) + facet_wrap(~ stat, scales = "free_x") +
  scale_colour_manual(values = col, guide = "none") +
  labs(title = "Observed values against the middle 95% of the permutation null", subtitle = "Grey bar = 95% of 2,000 permutations; dot = observed.", x = NULL, y = NULL) + th()
vsave(p, F, 5, "range_bars", h = 3.2)

# ---------------- 07 laterality ---------------------------------------------------------------
F <- "07_laterality"
lt <- rd("laterality_tests.csv") %>% mutate(sig = ifelse(p < .05, "p < .05", "p ≥ .05"),
       grp = ifelse(clinical, "Diagnostic group in", "Diagnostic group out"))
# v1: p-value histograms
p <- ggplot(lt, aes(p, fill = sig)) + geom_histogram(breaks = seq(0, 1, .05), colour = "white") +
  facet_wrap(~ region) + scale_fill_manual(values = sigcol, name = NULL) +
  labs(title = "Left vs right: p-values of the difference test across 192 specifications", x = "p (left − right)", y = "Specifications") + th()
vsave(p, F, 1, "p_histogram", h = 4)
# v2: left beta vs right beta
p <- ggplot(lt, aes(beta_right, beta_left, colour = sig)) + geom_abline(linetype = "22", colour = "grey50") +
  geom_point(size = 1.4, alpha = .8) + facet_wrap(~ region) + coord_equal() + scale_colour_manual(values = sigcol, name = "Difference test") +
  labs(title = "Left vs right stress slopes in each specification", subtitle = "Dashed = equal slopes. Below the line = stronger on the left.",
       x = "β right", y = "β left") + th()
vsave(p, F, 2, "left_vs_right", h = 5)
# v3: sorted differences coloured by diagnostic-group fork
d3 <- lt %>% group_by(region) %>% arrange(diff_beta, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup()
p <- ggplot(d3, aes(rank, diff_beta, colour = grp)) + geom_hline(yintercept = 0, colour = "grey45") +
  geom_linerange(aes(ymin = ci_low, ymax = ci_high), alpha = .2) + geom_point(size = .9) + facet_wrap(~ region) +
  scale_colour_manual(values = c(`Diagnostic group in` = "#6a4ce2", `Diagnostic group out` = "#00b894"), name = NULL) +
  scale_x_continuous(breaks = NULL) +
  labs(title = "Left − right difference, coloured by the diagnostic-group fork", x = "Specifications ranked by difference", y = "β left − β right (95% CI)") + th()
vsave(p, F, 3, "by_diag_group", h = 4.5)
# v4: by head-size method
hl <- c(none = "None", eTIV_cov = "eTIV cov.", proportion = "eTIV prop.", residual = "eTIV resid.", BrainSegVol_cov = "Brain vol.", TotalGrayVol_cov = "Grey matter")
p <- ggplot(lt %>% mutate(head = factor(hl[head], rev(hl))), aes(diff_beta, head, colour = sig)) +
  geom_vline(xintercept = 0, colour = "grey45") + geom_jitter(height = .15, size = 1.3, alpha = .8) +
  facet_grid(grp ~ region) + scale_colour_manual(values = sigcol, name = NULL) +
  labs(title = "Left − right difference by head-size method and diagnostic-group fork", x = "β left − β right", y = NULL) + th(9)
vsave(p, F, 4, "by_headsize", h = 5.5)
# v5: summary bars
s5 <- lt %>% group_by(region, grp) %>% summarise(pct = 100 * mean(p < .05), med = median(diff_beta), .groups = "drop")
p <- ggplot(s5, aes(pct, grp, fill = region)) + geom_col(width = .6) + geom_text(aes(label = sprintf("%.0f%%  (median diff %.3f)", pct, med)), hjust = -.05, size = 3) +
  facet_wrap(~ region, ncol = 1) + scale_fill_manual(values = col, guide = "none") + scale_x_continuous(limits = c(0, 70)) +
  labs(title = "Share of specifications with a significant left − right difference", x = "% of specifications p < .05", y = NULL) + th()
vsave(p, F, 5, "summary_bars", w = 8, h = 3.8)

# ---------------- 08 influence ------------------------------------------------------------------
F <- "08_influence"
ref <- grid %>% filter(head == "eTIV_cov", cat12, race, parent_educ, puberty, !clinical, transform == "raw")
fits <- ref %>% split(.$spec_id) %>% map(function(s) {
  ps <- prep_spec(s, data_common); f <- reformulate(c("x_z", ps$rhs), response = "y_z")
  list(s = s, d = ps$d, f = f, fit = lm(f, data = ps$d), rhs = ps$rhs) })
roi_of <- function(s) paste(s$side, s$region)
av <- map_dfr(fits, function(z) { Z <- model.matrix(reformulate(z$rhs), z$d)
  tibble(roi = roi_of(z$s), region = z$s$region, side = z$s$side, stress = z$d$stressth,
         rx = qr.resid(qr(Z), z$d$x_z), ry = qr.resid(qr(Z), z$d$y_z), cd = cooks.distance(z$fit)) })
# v1: added-variable plots
p <- ggplot(av, aes(rx, ry)) + geom_point(size = .9, alpha = .45) +
  geom_smooth(aes(colour = region, fill = region), method = "lm", formula = y ~ x, alpha = .15, linewidth = .8) +
  facet_grid(region ~ side) + scale_colour_manual(values = col, guide = "none") + scale_fill_manual(values = col, guide = "none") +
  labs(title = "Added-variable plots (reference specification)", subtitle = "Stress and volume each residualized on all covariates; slope = the partial association.",
       x = "Stress | covariates (z)", y = "Volume | covariates (z)") + th(9)
vsave(p, F, 1, "added_variable", h = 5.5)
# v2: stress-decile means
d2 <- av %>% group_by(roi, region, side) %>% mutate(dec = ntile(stress, 10)) %>% group_by(region, side, dec) %>%
  summarise(m = mean(ry), se = sd(ry) / sqrt(n()), s = median(stress), .groups = "drop")
p <- ggplot(d2, aes(s, m, colour = region)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_pointrange(aes(ymin = m - se, ymax = m + se), size = .3) + geom_line(alpha = .5) +
  facet_grid(region ~ side) + scale_colour_manual(values = col, guide = "none") +
  labs(title = "Adjusted volume by stress decile", subtitle = "Mean ± SE of covariate-adjusted volume in each tenth of the stress distribution.",
       x = "STRAIN total severity (decile median)", y = "Adjusted volume (z)") + th(9)
vsave(p, F, 2, "deciles", h = 5.5)
# v3: leave-one-out
loo <- map_dfr(fits, function(z) { dfr <- z$fit$df.residual - 1
  map_dfr(seq_len(nrow(z$d)), function(i) { t <- coef(summary(lm(z$f, data = z$d[-i, ])))["x_z", 3]
    tibble(roi = roi_of(z$s), region = z$s$region, side = z$s$side, stress = z$d$stressth[i], r = t / sqrt(t^2 + dfr)) }) })
full <- map_dfr(fits, function(z) { t <- coef(summary(z$fit))["x_z", 3]; tibble(region = z$s$region, side = z$s$side, r = t / sqrt(t^2 + z$fit$df.residual)) })
p <- ggplot(loo, aes(stress, r, colour = region)) + geom_hline(data = full, aes(yintercept = r), colour = "grey40") +
  geom_hline(yintercept = -r_crit, linetype = "22", colour = "grey50") + geom_point(size = .9, alpha = .7) +
  facet_grid(region ~ side) + scale_colour_manual(values = col, guide = "none") +
  labs(title = "Leave-one-out: partial r after dropping each participant", subtitle = "x = stress of the dropped participant; solid = full-sample r; dashed = p = .05.",
       x = "Stress of dropped participant", y = "Partial r without them") + th(9)
vsave(p, F, 3, "leave_one_out", h = 5.5)
# v4: Cook's distance vs stress
p <- ggplot(av, aes(stress, cd, colour = cd > 4 / nrow(data_common))) + geom_hline(yintercept = 4 / nrow(data_common), linetype = "22", colour = "grey45") +
  geom_point(size = 1.1) + facet_grid(region ~ side) + scale_colour_manual(values = c(`TRUE` = "#c0392b", `FALSE` = "grey60"), labels = c("≤ 4/n", "> 4/n"), name = "Cook's D") +
  labs(title = "Influential participants are spread across the stress range", x = "STRAIN total severity", y = "Cook's distance") + th(9)
vsave(p, F, 4, "cooks_vs_stress", h = 5.5)
# v5: robust vs OLS across the multiverse
rb <- rd("influence_robust_regression.csv") %>% filter(converged)
p <- ggplot(rb, aes(partial_r, rob_pr, colour = region)) + geom_abline(linetype = "22", colour = "grey50") +
  geom_point(size = .9, alpha = .5) + facet_wrap(~ region) + coord_equal() + scale_colour_manual(values = col, guide = "none") +
  labs(title = "Robust (MM) vs ordinary regression, every specification", subtitle = "Dashed = identical. Below the line = stronger when outliers are down-weighted.",
       x = "Partial r, OLS", y = "Partial r, robust MM") + th()
vsave(p, F, 5, "robust_vs_ols", h = 4.8)
message("25b done")
