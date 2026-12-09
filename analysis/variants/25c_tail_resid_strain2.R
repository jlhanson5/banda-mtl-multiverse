# 25c: variants of 09 tail alternatives, 10 residual diagnostics, 11 secondary STRAIN.
source("analysis/variants/vhelpers.R")
source("analysis/00_data.R"); source("analysis/fns.R")

# ---------------- 09 tail alternatives ----------------------------------------------------
F <- "09_tail_alternatives"
alts <- c("raw", "log", "winsor95", "winsor90", "rankit", "tertile", "quintile", "top20")
lab <- c(raw = "Raw (reference)", log = "log(x + 1)", winsor95 = "Winsorized 95th", winsor90 = "Winsorized 90th",
         rankit = "Rank-based normal", tertile = "Tertiles (trend)", quintile = "Quintiles (trend)", top20 = "Top 20% vs rest")
ta <- rd("tail_alternatives_results.csv") %>% mutate(v = factor(lab[stress_version], rev(lab[alts])),
        sig = ifelse(p < .05, "p < .05", "p ≥ .05"))
s9 <- ta %>% group_by(region, v) %>% summarise(med = median(partial_r), q1 = quantile(partial_r, .25), q3 = quantile(partial_r, .75),
        pct = 100 * mean(p < .05), .groups = "drop")
# v1: median + IQR
p <- ggplot(s9, aes(y = v, colour = region)) + refl() +
  geom_linerange(aes(xmin = q1, xmax = q3), linewidth = 2.2, position = position_dodge(width = .5)) +
  geom_point(aes(x = med), size = 2.6, shape = 21, fill = "white", stroke = 1, position = position_dodge(width = .5)) +
  scale_colour_manual(values = col, name = NULL, breaks = names(col)) +
  labs(title = "Handling the high-stress tail without dropping anyone", subtitle = "Circle = median partial r; bar = middle 50% of 288 specifications. Dashed = p = .05.",
       x = "Partial r", y = NULL) + th()
vsave(p, F, 1, "median_iqr", w = 8, h = 4.5)
# v2: % significant
p <- ggplot(s9, aes(pct, v, fill = region)) + geom_col(position = position_dodge(width = .75), width = .7) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), position = position_dodge(width = .75), hjust = -.2, size = 2.7) +
  scale_fill_manual(values = col, name = NULL, breaks = names(col)) + scale_x_continuous(limits = c(0, 100)) +
  labs(title = "Share of specifications significant under each way of scoring stress", x = "% of specifications p < .05", y = NULL) + th()
vsave(p, F, 2, "pct_significant", w = 8, h = 4.8)
# v3: ridgeline-style densities
p <- ggplot(ta, aes(partial_r, fill = region)) + refl() + geom_density(alpha = .55, colour = NA) +
  facet_grid(v ~ ., switch = "y") + scale_fill_manual(values = col, name = NULL) +
  labs(title = "Distribution of partial r under each stress scoring", x = "Partial r", y = NULL) +
  th(9) + theme(strip.text.y.left = element_text(angle = 0, hjust = 1), axis.text.y = element_blank(), panel.spacing.y = unit(0, "lines"))
vsave(p, F, 3, "densities", w = 8, h = 6)
# v4: each alternative vs raw, spec by spec
key <- c("region", "side", "head", "cat12", "race", "parent_educ", "clinical")
raw <- ta %>% filter(stress_version == "raw") %>% select(all_of(key), r_raw = partial_r)
d4 <- ta %>% filter(stress_version != "raw") %>% inner_join(raw, by = key, relationship = "many-to-many")
p <- ggplot(d4, aes(r_raw, partial_r, colour = region)) + geom_abline(linetype = "22", colour = "grey50") +
  geom_point(size = .9, alpha = .45) + facet_wrap(~ v, nrow = 2) + scale_colour_manual(values = col, name = NULL) + coord_equal() +
  labs(title = "Each alternative against the raw score, specification by specification", subtitle = "Dashed = identical estimates.",
       x = "Partial r, raw stress", y = "Partial r, alternative") + th(12) + theme(legend.position = "top")
vsave(p, F, 4, "vs_raw", w = 10, h = 7)
# v5: heatmap by ROI side
s5 <- ta %>% group_by(region, side, v) %>% summarise(med = median(partial_r), pct = 100 * mean(p < .05), .groups = "drop")
p <- ggplot(s5, aes(side, v, fill = med)) + geom_tile(colour = "white", linewidth = .8) +
  geom_text(aes(label = sprintf("%.2f\n%.0f%%", med, pct)), size = 2.6, lineheight = .9) + facet_wrap(~ region) +
  scale_fill_gradient(low = "#1a4f8f", high = "#eef3fb", name = "Median r") +
  labs(title = "Median partial r (and % significant) by ROI and stress scoring", x = NULL, y = NULL) +
  th() + theme(panel.grid = element_blank(), legend.position = "right")
vsave(p, F, 5, "heatmap_roi", w = 8, h = 5)

# ---------------- 10 residual diagnostics ---------------------------------------------------
F <- "10_residual_diagnostics"
rdx <- rd("residual_diagnostics_results.csv")
# v1: Shapiro-Wilk W across specs
p <- ggplot(rdx, aes(sw_W, fill = region)) + geom_histogram(bins = 40, colour = "white", linewidth = .2) +
  facet_wrap(~ region) + scale_fill_manual(values = col, guide = "none") +
  labs(title = "Residual normality across every specification", subtitle = sprintf("Shapiro-Wilk W (1 = perfectly normal). Minimum W = %.3f; %.1f%% of specifications p < .05.",
       min(rdx$sw_W), 100 * mean(rdx$sw_p < .05)), x = "Shapiro-Wilk W", y = "Specifications") + th()
vsave(p, F, 1, "sw_hist", h = 4)
# v2: Breusch-Pagan p-values
p <- ggplot(rdx, aes(bp_p, fill = bp_p < .05)) + geom_histogram(breaks = seq(0, 1, .05), colour = "white") +
  facet_wrap(~ region) + scale_fill_manual(values = c(`TRUE` = "#c0392b", `FALSE` = "grey65"), labels = c("p ≥ .05", "p < .05"), name = NULL) +
  labs(title = "Heteroscedasticity tests across every specification", subtitle = "Koenker Breusch-Pagan p-values; red = evidence of unequal variance.",
       x = "Breusch-Pagan p", y = "Specifications") + th()
vsave(p, F, 2, "bp_hist", h = 4)
# v3: OLS vs HC3 p
p <- ggplot(rdx, aes(p_ols, p_hc3, colour = region)) + geom_abline(linetype = "22", colour = "grey50") +
  annotate("rect", xmin = 0, xmax = .05, ymin = .05, ymax = Inf, fill = "#c0392b", alpha = .07) +
  annotate("rect", xmin = .05, xmax = Inf, ymin = 0, ymax = .05, fill = "#c0392b", alpha = .07) +
  geom_point(size = .8, alpha = .5) + facet_wrap(~ region) + scale_colour_manual(values = col, guide = "none") +
  scale_x_log10() + scale_y_log10() +
  labs(title = "Ordinary vs heteroscedasticity-robust (HC3) p-values", subtitle = "Shaded = the two disagree on p < .05. Log scales.",
       x = "p, OLS", y = "p, HC3") + th()
vsave(p, F, 3, "ols_vs_hc3", h = 4.5)
# v4: skew vs excess kurtosis
p <- ggplot(rdx, aes(resid_skew, resid_exkurt, colour = region)) + geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(size = .8, alpha = .5) + scale_colour_manual(values = col, name = NULL) +
  labs(title = "Residual shape across every specification", subtitle = "0, 0 = normal. |skew| < 1 and |excess kurtosis| < 2 are conventional comfort zones.",
       x = "Residual skewness", y = "Residual excess kurtosis") + th()
vsave(p, F, 4, "skew_kurtosis", w = 7, h = 5)
# v5: Q-Q and residual-vs-fitted for the two total ROIs (reference spec)
ref <- grid %>% filter(head == "eTIV_cov", cat12, race, parent_educ, puberty, !clinical, transform == "raw", side == "Total")
rr <- map_dfr(split(ref, ref$spec_id), function(s) { ps <- prep_spec(s, data_common)
  fit <- lm(reformulate(c("x_z", ps$rhs), response = "y_z"), data = ps$d)
  tibble(region = s$region, res = rstandard(fit), fitted = fitted(fit)) })
q <- ggplot(rr, aes(sample = res, colour = region)) + stat_qq(size = .8) + stat_qq_line(colour = "grey30") +
  facet_wrap(~ region) + scale_colour_manual(values = col, guide = "none") + labs(title = "A. Normal Q-Q", x = "Theoretical", y = "Standardized residual") + th(9)
f <- ggplot(rr, aes(fitted, res, colour = region)) + geom_hline(yintercept = 0, colour = "grey50") + geom_point(size = .8, alpha = .6) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "grey20", linewidth = .5) +
  facet_wrap(~ region) + scale_colour_manual(values = col, guide = "none") + labs(title = "B. Residuals vs fitted", x = "Fitted", y = "Standardized residual") + th(9)
vsave(q / f + plot_annotation(title = "Reference specification, total volumes", theme = theme(plot.title = element_text(face = "bold"))), F, 5, "qq_fitted_total", w = 7.5, h = 6.5)

# ---------------- 11 secondary STRAIN --------------------------------------------------------
F <- "11_strain_secondary"
sl <- c(stressth = "Total severity (primary)", stressct = "Total count", evntth = "Acute severity",
        evntct = "Acute count", diffth = "Chronic severity", diffct = "Chronic count")
ss <- rd("strain_secondary_results.csv") %>% mutate(label = factor(sl[score], rev(sl)))
s11 <- ss %>% group_by(region, side, label) %>% summarise(med = median(partial_r), q1 = quantile(partial_r, .25),
        q3 = quantile(partial_r, .75), pct = 100 * mean(p < .05), .groups = "drop")
# v1: median + IQR by ROI
p <- ggplot(s11, aes(y = label, colour = region)) + refl() +
  geom_linerange(aes(xmin = q1, xmax = q3), linewidth = 2) + geom_point(aes(x = med), shape = 21, fill = "white", size = 2.3, stroke = 1) +
  facet_grid(region ~ side) + scale_colour_manual(values = col, guide = "none") +
  labs(title = "Alternative STRAIN scores through the full multiverse", subtitle = "Circle = median partial r; bar = middle 50% of 192 specifications per ROI.", x = "Partial r", y = NULL) + th(9)
vsave(p, F, 1, "median_iqr", h = 5.5)
# v2: heatmap
p <- ggplot(s11, aes(side, label, fill = med)) + geom_tile(colour = "white", linewidth = .8) +
  geom_text(aes(label = sprintf("%.2f\n%.0f%%", med, pct)), size = 2.6, lineheight = .9) + facet_wrap(~ region) +
  scale_fill_gradient(low = "#1a4f8f", high = "#eef3fb", name = "Median r") +
  labs(title = "Median partial r (and % significant) for each STRAIN score", x = NULL, y = NULL) +
  th() + theme(panel.grid = element_blank(), legend.position = "right")
vsave(p, F, 2, "heatmap", w = 8, h = 4.5)
# v3: % significant
p <- ggplot(s11, aes(pct, label, fill = region)) + geom_col(width = .7) + geom_text(aes(label = sprintf("%.0f%%", pct)), hjust = -.2, size = 2.6) +
  facet_grid(region ~ side) + scale_fill_manual(values = col, guide = "none") + scale_x_continuous(limits = c(0, 115), breaks = c(0, 50, 100)) +
  labs(title = "Share of specifications significant, by STRAIN score", x = "% of 192 specifications p < .05", y = NULL) + th(9)
vsave(p, F, 3, "pct_significant", h = 5.5)
# v4: severity vs count, paired
s4 <- s11 %>% mutate(metric = ifelse(grepl("count", label), "Count", "Severity"),
                     domain = sub(" .*", "", sub(" \\(primary\\)", "", as.character(label))))
p <- ggplot(s4, aes(med, domain, colour = region)) + refl() + geom_line(aes(group = interaction(domain, region)), colour = "grey75") +
  geom_point(aes(shape = metric), size = 2.6, stroke = 1) + facet_grid(region ~ side) +
  scale_shape_manual(values = c(Severity = 16, Count = 1), name = NULL) + scale_colour_manual(values = col, guide = "none") +
  labs(title = "Severity vs count scoring of the same stressors", subtitle = "Median partial r; line joins the two scorings.", x = "Median partial r", y = NULL) + th(9)
vsave(p, F, 4, "severity_vs_count", h = 4.8)
# v5: score intercorrelations + median r
cm <- rd("strain_correlations.csv"); names(cm) <- c("a", cm[[1]]); cl <- cm %>% pivot_longer(-a, names_to = "b", values_to = "r") %>%
  mutate(a = factor(a, rev(sl)), b = factor(b, sl))
p1 <- ggplot(cl, aes(b, a, fill = r)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", r)), size = 2.7) +
  scale_fill_gradient(low = "#eef3fb", high = "#1a4f8f", limits = c(.6, 1), guide = "none") +
  labs(title = "A. Correlations among STRAIN scores", subtitle = "Below diagonal: Pearson. Above diagonal: Spearman.", x = NULL, y = NULL) + th(9) + theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
p2 <- ggplot(s11 %>% filter(side == "Total"), aes(med, label, colour = region)) + refl() + geom_point(size = 2.6) +
  scale_colour_manual(values = col, name = NULL) + labs(title = "B. Median r, total volume", x = "Median partial r", y = NULL) + th(9)
vsave(p1 + p2 + plot_layout(widths = c(1.1, 1)), F, 5, "correlations", w = 11, h = 4.6)
message("25c done")
