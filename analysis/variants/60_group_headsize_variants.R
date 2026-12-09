# 60: candidate figures for the two reviewer gaps left after S11-S13. Jamie, 2026-12-03: "Other figures prompted by
# reviewers comments?" -> recommended (1) diagnostic group (R1.8, R2.7, R3: does the association hold within groups?)
# and (2) head-size options (R2.4: are the strongest effects from non-credible no-adjustment models?) -> "Draw both".
# Variants only. Run from the project root.
suppressMessages(source("analysis/00_data.R"))
suppressPackageStartupMessages({ library(ggplot2); library(purrr) })
out <- "figures_review/3_variants"; o <- "output"
red <- "#c0392b"; ora <- "#f47230"; ink <- "grey15"; mute <- "grey40"
rc <- c(Amygdala = red, Hippocampus = ora)
gcol <- c(Control = "grey45", Anxiety = "#2f7f8f", Depression = "#6b4c9a")
th <- theme_minimal(base_size = 11.5) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 10, colour = "grey25"),
  plot.caption = element_text(size = 8.8, colour = mute, hjust = 0), strip.text = element_text(hjust = 0, face = "bold"))
cw <- function(x, n = 130) paste(strwrap(x, n), collapse = "\n")
vs <- function(g, f, w = 10, h = 6) ggsave(file.path(out, f), g, width = w, height = h, dpi = 200, bg = "white")
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", ifelse(abs(r) < .005, 0, r)))
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
roil <- setNames(paste(sub("\\..*", "", roi_vars), tolower(sub(".*\\.", "", roi_vars))), roi_vars)
roif <- function(x) factor(roil[x], roil)

# ================================================================ (1) diagnostic group
# Reference specification as in S4: eTIV covariate + age, sex, puberty, CAT12, race, parental education; raw stress.
d <- data_common %>% mutate(s_z = as.numeric(scale(stressth)))
covs <- c("interview_age", "sex", "puberty_mean", "CAT12_Grade", "race_cat", "parent_educ_3level", "eTIV")
pr_of <- function(fit, term = "s_z") { tt <- summary(fit)$coefficients[term, ]; dfr <- fit$df.residual
  r <- tt[["t value"]] / sqrt(tt[["t value"]]^2 + dfr); se <- 1 / sqrt(dfr - 1)
  c(r = r, lo = tanh(atanh(r) - 1.96 * se), hi = tanh(atanh(r) + 1.96 * se), p = tt[["Pr(>|t|)"]], df = dfr) }
res <- map_dfr(roi_vars, function(v) {
  dd <- mutate(d, y = as.numeric(scale(.data[[v]])))
  f0 <- reformulate(c("s_z", covs), "y"); f1 <- reformulate(c("s_z", covs, "phenotype"), "y")
  fi <- reformulate(c("s_z * phenotype", covs), "y")
  pint <- anova(lm(f1, dd), lm(fi, dd))$`Pr(>F)`[2]
  rows <- list(c(what = "All, not adjusted for group", pr_of(lm(f0, dd))), c(what = "All, adjusted for group", pr_of(lm(f1, dd))))
  for (g in levels(d$phenotype)) {
    dg <- filter(dd, phenotype == g) %>% mutate(s_z = as.numeric(scale(stressth)))
    rows[[length(rows) + 1]] <- c(what = paste("Within", g), pr_of(lm(f0, dg)))
  }
  bind_rows(lapply(rows, function(x) as.data.frame(as.list(x)))) %>% mutate(roi = v, p_int = pint)
}) %>% mutate(across(c(r, lo, hi, p, df), as.numeric), roi = roif(roi), region = sub(".* ", "", roi) %>% tools::toTitleCase(),
              what = factor(what, c("All, not adjusted for group", "All, adjusted for group", paste("Within", levels(d$phenotype)))))
# write.csv(res, ...) retired: 61 owns output/group_within_between.csv (Jamie, 2026-12-03: "Let's do: Z_group_01, Z_head_03")
pint <- distinct(res, roi, region, p_int)
cat("Stress x group interaction p by ROI:\n"); print(mutate(pint, p_int = round(p_int, 3)))
capG <- cw(paste0("Reference specification: volume regressed on stress with age, sex, puberty, CAT12 quality, race, parental education and eTIV; raw stress. ",
  "Within-group fits re-standardize stress inside each group (n = 59, 69, 59). Stress × group interaction (2 df F test) for each ROI: ",
  paste(sprintf("%s %s", pint$roi, pf(pint$p_int)), collapse = "; "), ". N = 187."))

# adjusted volume: residual of volume on covariates (not stress, not group)
adj <- map_dfr(roi_vars, function(v) {
  dd <- mutate(d, y = as.numeric(scale(.data[[v]])))
  mutate(dd, a = resid(lm(reformulate(covs, "y"), dd)), roi = v) %>% select(src_subject_id, stressth, phenotype, a, roi)
}) %>% mutate(roi = roif(roi))
tot <- c("Total amygdala", "Total hippocampus")
ttlG <- "Does the stress–volume association hold within diagnostic groups?"
lab_int <- pint %>% mutate(t = paste("Stress × group", pf(p_int)))

# G_01: all six ROIs, group-coloured points, group slopes, overall dashed
g <- ggplot(adj, aes(stressth, a)) + geom_point(aes(colour = phenotype), size = 1.1, alpha = .55) +
  geom_smooth(aes(colour = phenotype), method = "lm", formula = y ~ x, se = FALSE, linewidth = .8) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = ink, linetype = "dashed", linewidth = .7) +
  geom_text(data = lab_int, aes(x = Inf, y = Inf, label = t), hjust = 1.05, vjust = 1.4, size = 3, colour = ink) +
  facet_wrap(~ roi, nrow = 2) + scale_colour_manual(values = gcol, name = NULL) +
  labs(title = ttlG, subtitle = "Coloured lines = fit within each group; dashed = fit across everyone", x = "Total lifetime stressor severity (STRAIN)",
       y = "Adjusted volume (SD)", caption = capG) + th + theme(legend.position = "top")
vs(g, "Z_group_01_scatter_six.png", w = 11, h = 7.5)

# G_02: two total ROIs only, larger
g <- ggplot(filter(adj, roi %in% tot), aes(stressth, a)) + geom_point(aes(colour = phenotype), size = 1.6, alpha = .55) +
  geom_smooth(aes(colour = phenotype, fill = phenotype), method = "lm", formula = y ~ x, se = TRUE, alpha = .08, linewidth = .9) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = ink, linetype = "dashed", linewidth = .8) +
  geom_text(data = filter(lab_int, roi %in% tot), aes(x = Inf, y = Inf, label = t), hjust = 1.05, vjust = 1.4, size = 3.3, colour = ink) +
  facet_wrap(~ roi, nrow = 1) + scale_colour_manual(values = gcol, name = NULL) + scale_fill_manual(values = gcol, guide = "none") +
  labs(title = ttlG, subtitle = "Total volumes. Coloured lines (shaded 95% CI) = fit within each group; dashed = fit across everyone",
       x = "Total lifetime stressor severity (STRAIN)", y = "Adjusted volume (SD)", caption = capG) + th + theme(legend.position = "top")
vs(g, "Z_group_02_scatter_totals.png", w = 10, h = 5.8)

# G_03: forest of partial r, overall vs adjusted vs within each group
wcol <- c("All, not adjusted for group" = ink, "All, adjusted for group" = "grey55", setNames(gcol, paste("Within", names(gcol))))
g <- ggplot(res, aes(r, what, colour = what)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = .7) + geom_point(size = 2.4) +
  geom_text(aes(label = rf(r)), vjust = -.9, size = 2.8, show.legend = FALSE) +
  facet_wrap(~ roi, nrow = 2) + scale_colour_manual(values = wcol, guide = "none") + scale_y_discrete(limits = rev) +
  labs(title = ttlG, subtitle = "Partial r (95% CI) for stress: across everyone, adjusted for group, and fitted inside each group",
       x = "Partial r (stress, volume)", y = NULL, caption = capG) + th
vs(g, "Z_group_03_forest.png", w = 11, h = 6.5)

# G_04: forest grouped by ROI on one axis, within-group only, dodged
rw <- filter(res, grepl("^Within", what)) %>% mutate(g = sub("Within ", "", what))
g <- ggplot(rw, aes(r, roi, colour = g)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(data = filter(res, what == "All, not adjusted for group"), aes(r, roi), inherit.aes = FALSE, shape = 124, size = 7, colour = ink) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(.6), linewidth = .6) +
  geom_point(position = position_dodge(.6), size = 2.2) + scale_colour_manual(values = gcol, name = NULL) + scale_y_discrete(limits = rev) +
  labs(title = ttlG, subtitle = "Within-group partial r (95% CI); black tick = estimate across everyone",
       x = "Partial r (stress, volume)", y = NULL, caption = capG) + th + theme(legend.position = "top")
vs(g, "Z_group_04_forest_dodged.png", w = 9.5, h = 6)

# G_05: between vs within: group means (big points) plus within-group slopes, totals only
mn <- adj %>% filter(roi %in% tot) %>% group_by(roi, phenotype) %>% summarise(sx = mean(stressth), ay = mean(a), .groups = "drop")
g <- ggplot(filter(adj, roi %in% tot), aes(stressth, a, colour = phenotype)) + geom_point(size = 1.1, alpha = .25) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = .9) +
  geom_line(data = mn, aes(sx, ay, group = 1), colour = ink, linetype = "dotted", linewidth = .7) +
  geom_point(data = mn, aes(sx, ay, fill = phenotype), shape = 21, colour = "white", size = 5, stroke = 1) +
  facet_wrap(~ roi, nrow = 1) + scale_colour_manual(values = gcol, name = NULL) + scale_fill_manual(values = gcol, guide = "none") +
  labs(title = "Between groups and within groups", subtitle = "Large points = group means (dotted = the between-group trend); lines = the stress slope inside each group",
       x = "Total lifetime stressor severity (STRAIN)", y = "Adjusted volume (SD)", caption = capG) + th + theme(legend.position = "top")
vs(g, "Z_group_05_between_within.png", w = 10, h = 5.8)

# ================================================================ (2) head-size options
core <- read.csv(file.path(o, "core_multiverse_results.csv")) %>% filter(sample == "common", primary)
stopifnot(nrow(core) == 1152)
hl <- c(none = "No adjustment", eTIV_cov = "eTIV (covariate)", proportion = "Proportion of eTIV", residual = "Residual on eTIV",
        BrainSegVol_cov = "Brain volume (covariate)", TotalGrayVol_cov = "Grey matter (covariate)")
stopifnot(all(core$head %in% names(hl)))
core <- core %>% mutate(hd = factor(hl[head], hl), roi = factor(paste(side, tolower(region)), roil), sig = p < .05)
hs <- core %>% group_by(region, roi, hd) %>% summarise(n = n(), med = median(partial_r), lo = min(partial_r), hi = max(partial_r),
                                                      pct = 100 * mean(sig), .groups = "drop")
# write.csv(hs, ...) retired: 61 owns output/headsize_by_roi_summary.csv
stopifnot(all(hs$n == 32))
ov <- core %>% group_by(region) %>% summarise(all = median(partial_r), nonone = median(partial_r[head != "none"]), .groups = "drop")
capH <- cw(sprintf("Primary multiverse, N = 187: 32 specifications per head-size option and ROI (CAT12, race, parental education, diagnostic group, stress scaling). Median partial r with all specifications / without the no-adjustment specifications: amygdala %s / %s, hippocampus %s / %s.",
                   rf(ov$all[1]), rf(ov$nonone[1]), rf(ov$all[2]), rf(ov$nonone[2])))
ttlH <- "Do the strongest effects come from the no-adjustment models?"

g <- ggplot(hs, aes(med, hd, colour = region)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = .7) + geom_point(size = 2.4) +
  facet_wrap(~ roi, nrow = 2) + scale_colour_manual(values = rc, guide = "none") + scale_y_discrete(limits = rev) +
  labs(title = ttlH, subtitle = "Median partial r (point) and range across the 32 specifications for each head-size option",
       x = "Partial r (stress, volume)", y = NULL, caption = capH) + th
vs(g, "Z_head_01_median_range.png", w = 11, h = 6.5)

g <- ggplot(core, aes(partial_r, hd, colour = region)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_jitter(aes(alpha = sig), height = .15, width = 0, size = 1.1) + scale_alpha_manual(values = c(`TRUE` = .85, `FALSE` = .25), guide = "none") +
  stat_summary(fun = median, geom = "point", shape = 124, size = 6, colour = ink) +
  facet_wrap(~ roi, nrow = 2) + scale_colour_manual(values = rc, guide = "none") + scale_y_discrete(limits = rev) +
  labs(title = ttlH, subtitle = "Every specification (solid = p < .05, faint = p ≥ .05); black tick = median",
       x = "Partial r (stress, volume)", y = NULL, caption = capH) + th
vs(g, "Z_head_02_all_specs.png", w = 11, h = 6.5)

g <- ggplot(hs, aes(pct, hd, fill = region)) + geom_col(alpha = .6, width = .7) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), hjust = -.15, size = 3, colour = ink) +
  facet_wrap(~ roi, nrow = 2) + scale_fill_manual(values = rc, guide = "none") + scale_y_discrete(limits = rev) +
  scale_x_continuous(limits = c(0, 112), breaks = c(0, 50, 100)) +
  labs(title = ttlH, subtitle = "Share of the 32 specifications for each head-size option with p < .05",
       x = "% of specifications with p < .05", y = NULL, caption = capH) + th
vs(g, "Z_head_03_pct_sig.png", w = 11, h = 6.5)

ranked <- core %>% group_by(roi) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rank = row_number(), isnone = head == "none") %>% ungroup()
g <- ggplot(ranked, aes(rank, partial_r)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(data = filter(ranked, !isnone), colour = "grey75", size = 1) +
  geom_point(data = filter(ranked, isnone), aes(colour = region), size = 1.8) +
  facet_wrap(~ roi, nrow = 2) + scale_colour_manual(values = rc, guide = "none") + scale_x_continuous(breaks = c(1, 96, 192)) +
  labs(title = ttlH, subtitle = "Each ROI's 192 specifications ranked by partial r; coloured = no head-size adjustment (32 per ROI), grey = the rest",
       x = "Rank (most negative first)", y = "Partial r (stress, volume)", caption = capH) + th
vs(g, "Z_head_04_curve_highlight.png", w = 11, h = 6.5)

sub3 <- list("All six options" = names(hl), "Without no adjustment" = setdiff(names(hl), "none"),
             "eTIV-based only" = c("eTIV_cov", "proportion", "residual"))
ds <- imap_dfr(sub3, function(h, nm) core %>% filter(head %in% h) %>% group_by(region, roi) %>%
  summarise(med = median(partial_r), pct = 100 * mean(sig), n = n(), .groups = "drop") %>% mutate(set = nm)) %>%
  mutate(set = factor(set, names(sub3)))
ds <- mutate(ds, yy = 7 - as.integer(roi) + c(.22, 0, -.22)[as.integer(set)])
g <- ggplot(ds, aes(med, yy)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_path(aes(group = roi), colour = "grey70") + geom_point(aes(shape = set, colour = region), size = 2.8, stroke = 1) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), hjust = -.5, size = 2.8, colour = mute) +
  scale_shape_manual(values = c(16, 1, 17), name = NULL) + scale_colour_manual(values = rc, guide = "none") +
  scale_y_continuous(breaks = 6:1, labels = levels(ds$roi)) +
  labs(title = ttlH, subtitle = "Median partial r when the less defensible head-size options are dropped; grey = % of specifications with p < .05",
       x = "Median partial r (stress, volume)", y = NULL, caption = capH) + th + theme(legend.position = "top")
vs(g, "Z_head_05_subsets.png", w = 9, h = 5.5)
print(ds %>% mutate(med = round(med, 3), pct = round(pct)) %>% arrange(roi, set), n = 30)
cat("60 done.\n")
