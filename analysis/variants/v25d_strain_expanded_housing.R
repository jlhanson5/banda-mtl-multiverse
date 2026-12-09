# 25d: variants for review figures 12-16 (expanded STRAIN heatmap, forest, curve,
# permutation; housing check). Run from project root.
source("analysis/variants/vhelpers.R")
suppressPackageStartupMessages(library(forcats))

meas <- rd("strain_expanded_measures.csv")
fam_ord <- c("Core", "Life domain", "Characteristic")
famcol <- c(Core = "grey25", `Life domain` = "#6a4ce2", Characteristic = "#00b894")
res <- rd("strain_expanded_results.csv") %>% mutate(
  family = factor(family, fam_ord), side = factor(side, c("Left", "Right", "Total")),
  sig = factor(case_when(p_maxT < .05 ~ names(tier)[1], p_fdr < .05 ~ names(tier)[2],
                         p < .05 ~ names(tier)[3], TRUE ~ names(tier)[4]), names(tier)),
  row = paste0(label, " (", tolower(metric), ")"))
row_ord <- with(meas[order(match(meas$family, fam_ord), meas$metric == "Count"), ],
                paste0(label, " (", tolower(metric), ")"))
res$row <- factor(res$row, rev(row_ord))
stopifnot(nrow(res) == 216, !anyNA(res$row))
lw  <- c(1.3, .7, .3); names(lw) <- names(tier)[1:3]
div <- scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647", midpoint = 0,
                            limits = c(-.3, .3), oob = scales::squish, name = "Partial r")
hm_theme <- function(b = 8.5) theme_minimal(base_size = b) + theme(
  panel.grid = element_blank(), strip.text.y = element_text(angle = 0, face = "bold"),
  strip.background = element_rect(fill = "grey95", colour = NA), strip.text.x = element_text(face = "bold"),
  plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "grey30"),
  legend.position = "right")
boxes <- function() list(
  geom_tile(data = ~ subset(.x, p < .05), aes(linewidth = sig), fill = NA, colour = "grey10", width = .9, height = .82),
  scale_linewidth_manual(values = lw, name = "Box = p < .05", drop = TRUE),
  guides(linewidth = guide_legend(override.aes = list(fill = "white"), order = 1)))

# ---------------- 12 heatmap ----------------
F <- "12_strain_expanded_heatmap"
# v1 severity scores only
d <- res %>% filter(metric == "Severity") %>% mutate(row = droplevels(row))
p <- ggplot(d, aes(side, row, fill = partial_r)) + geom_tile(colour = "white", linewidth = .6) + boxes() +
  geom_text(aes(label = sprintf("%.2f", partial_r)), size = 2.6, colour = "grey10") + div +
  facet_grid(family ~ region, scales = "free_y", space = "free_y") + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Severity scores only (18 of 36)",
       subtitle = "Boxed = p < .05; thicker box = survives stricter correction (108 models per region).") + hm_theme(9)
vsave(p, F, 1, "severity_only", w = 8, h = 6.5)
# v2 rows ordered by mean r across the six ROIs, no family split
o2 <- res %>% group_by(row) %>% summarise(m = mean(partial_r)) %>% arrange(desc(m)) %>% pull(row) %>% as.character()
d <- res %>% mutate(row = factor(row, o2))
p <- ggplot(d, aes(side, row, fill = partial_r)) + geom_tile(colour = "white", linewidth = .6) + boxes() +
  geom_text(aes(label = sprintf("%.2f", partial_r)), size = 2.3, colour = "grey10") + div +
  facet_grid(. ~ region) + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Scores ranked by mean association across the six ROIs",
       subtitle = "Most negative at the bottom. Boxed = p < .05.") + hm_theme()
vsave(p, F, 2, "ranked_rows", w = 8, h = 10)
# v3 total volumes only, one column per region
d <- res %>% filter(side == "Total")
p <- ggplot(d, aes(region, row, fill = partial_r)) + geom_tile(colour = "white", linewidth = .6) + boxes() +
  geom_text(aes(label = sprintf("%.2f", partial_r)), size = 2.6, colour = "grey10") + div +
  facet_grid(family ~ ., scales = "free_y", space = "free_y") + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Total volumes only", subtitle = "Boxed = p < .05.") + hm_theme(9)
vsave(p, F, 3, "total_only", w = 6, h = 10)
# v4 dot matrix: size = |r|, fill = r, ring = significance tier
p <- ggplot(res, aes(side, row)) +
  geom_point(aes(size = abs(partial_r), fill = partial_r), shape = 21, colour = "white", stroke = .3) +
  geom_point(data = ~ subset(.x, p < .05), aes(size = abs(partial_r), colour = sig), shape = 21, fill = NA, stroke = .9) +
  div + scale_size_area(max_size = 6.5, name = "|r|") +
  scale_colour_manual(values = tier[1:3], name = "Ring = p < .05", drop = TRUE) +
  facet_grid(family ~ region, scales = "free_y", space = "free_y") + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Dot matrix: size and colour = partial r",
       subtitle = "Ring colour = strictest correction passed.") + hm_theme()
vsave(p, F, 4, "dot_matrix", w = 8, h = 10)
# v5 colour only significant cells; everything else blank
d <- res %>% mutate(fill = ifelse(p < .05, partial_r, NA))
p <- ggplot(d, aes(side, row, fill = fill)) + geom_tile(colour = "grey88", linewidth = .4) +
  geom_text(aes(label = sprintf("%.2f", partial_r), colour = p < .05), size = 2.3, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "grey5", `FALSE` = "grey60")) +
  scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647", midpoint = 0, limits = c(-.3, .3),
                       oob = scales::squish, na.value = "white", name = "Partial r\n(p < .05)") +
  facet_grid(family ~ region, scales = "free_y", space = "free_y") + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Only p < .05 cells are coloured",
       subtitle = "Grey text = not significant.") + hm_theme()
vsave(p, F, 5, "sig_only_colour", w = 8, h = 10)

# ---------------- 13 forest ----------------
F <- "13_strain_expanded"
dodge <- position_dodge(width = .6)
# v1 total ROIs only
d <- res %>% filter(side == "Total")
p <- ggplot(d, aes(partial_r, row, colour = sig)) + refl() +
  geom_errorbarh(aes(xmin = pr_ci_low, xmax = pr_ci_high), height = 0, linewidth = .45) + geom_point(size = 1.8) +
  scale_colour_manual(values = tier, name = NULL, drop = FALSE) +
  facet_grid(family ~ region, scales = "free_y", space = "free_y") +
  labs(title = "Expanded STRAIN, total volumes", subtitle = "Partial r with 95% CI; dashed = approx. p = .05.",
       x = "Partial r", y = NULL) + th(9) + theme(strip.text.y = element_text(angle = 0), panel.spacing.x = unit(1.2, "lines"))
vsave(p, F, 1, "total_only", w = 9, h = 8.5)
# v2 count vs severity of the same stressor (total ROIs)
d <- res %>% filter(side == "Total") %>% mutate(lab = factor(label, rev(unique(meas$label))))
p <- ggplot(d, aes(partial_r, lab)) + refl() +
  geom_line(aes(group = lab), colour = "grey70", linewidth = .6) +
  geom_point(aes(shape = metric, fill = sig), size = 2.4, colour = "grey15", stroke = .4) +
  scale_shape_manual(values = c(Count = 21, Severity = 24), name = NULL) +
  scale_fill_manual(values = tier, name = NULL, drop = FALSE) + guides(fill = guide_legend(override.aes = list(shape = 21))) +
  facet_grid(family ~ region, scales = "free_y", space = "free_y") +
  labs(title = "Count vs severity scoring of the same stressor", subtitle = "Total volumes; line joins the two scorings.",
       x = "Partial r", y = NULL) + th(9) + theme(strip.text.y = element_text(angle = 0), legend.box = "vertical")
vsave(p, F, 2, "count_vs_severity", w = 9, h = 6.5)
# v3 caterpillar: all 108 models per region, sorted
d <- res %>% group_by(region) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup()
p <- ggplot(d, aes(rank, partial_r, colour = sig)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .35) +
  geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high), linewidth = .35, alpha = .7) + geom_point(size = 1.1) +
  scale_colour_manual(values = tier, name = NULL, drop = FALSE) + facet_wrap(~ region) +
  labs(title = "All 216 models, sorted", subtitle = "Each = one STRAIN score x ROI side; 95% CI.",
       x = "Rank within region", y = "Partial r") + th(10)
vsave(p, F, 3, "caterpillar", w = 9, h = 4.8)
# v4 severity scores, total ROIs, with % exposed
d <- res %>% filter(side == "Total", metric == "Severity") %>% mutate(lab = factor(label, rev(unique(meas$label))))
ex <- d %>% distinct(family, lab, pct_nonzero)
p1 <- ggplot(d, aes(partial_r, lab, colour = region)) + refl() +
  geom_errorbarh(aes(xmin = pr_ci_low, xmax = pr_ci_high), height = 0, linewidth = .45, position = dodge) +
  geom_point(aes(shape = p < .05), size = 2, position = dodge) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "p < .05", `FALSE` = "p ≥ .05"), name = NULL) +
  scale_colour_manual(values = col, name = NULL) + facet_grid(family ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Partial r (95% CI)", y = NULL) + th(9) + theme(strip.text.y = element_blank())
p2 <- ggplot(ex, aes(pct_nonzero, lab)) + geom_col(fill = "grey75", width = .6) +
  geom_text(aes(label = sprintf("%.0f%%", pct_nonzero)), hjust = -.15, size = 2.6, colour = "grey20") +
  facet_grid(family ~ ., scales = "free_y", space = "free_y") + scale_x_continuous(limits = c(0, 120), breaks = c(0, 50, 100)) +
  labs(x = "% exposed", y = NULL) + th(9) + theme(axis.text.y = element_blank(), strip.text.y = element_text(angle = 0))
vsave(p1 + p2 + plot_layout(widths = c(3, 1)) + plot_annotation(title = "Severity scores with exposure rate",
      subtitle = "Rare stressors (low % exposed) give wide intervals.", theme = th(10)), F, 4, "severity_exposure", w = 9.5, h = 6.5)
# v5 family-level summaries: distribution of r per family x side
p <- ggplot(res, aes(partial_r, fct_rev(family))) + refl() +
  geom_boxplot(width = .5, outlier.shape = NA, colour = "grey40", fill = NA) +
  geom_jitter(aes(colour = sig), height = .15, width = 0, size = 1.2) +
  scale_colour_manual(values = tier, name = NULL, drop = FALSE) + facet_grid(side ~ region) +
  labs(title = "Associations by score family", subtitle = "Each point = one score; box = median and IQR.",
       x = "Partial r", y = NULL) + th(10)
vsave(p, F, 5, "family_summary", w = 9, h = 6.5)

# ---------------- 14 curve ----------------
F <- "14_strain_expanded_curve"
env <- rd("strain_expanded_null_curve.csv")
cv <- res %>% group_by(region) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>%
  left_join(env, by = c("region", "rank"))
stopifnot(!anyNA(cv$mid))
hl <- function() list(geom_hline(yintercept = 0, colour = "grey45", linewidth = .35),
                      geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .35))
# v1 CIs, no null band
p <- ggplot(cv, aes(rank, partial_r, colour = sig)) + hl() +
  geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high), linewidth = .35, alpha = .6) + geom_point(size = 1.1) +
  scale_colour_manual(values = tier, name = NULL, drop = FALSE) + facet_wrap(~ region) +
  labs(title = "Ranked associations with 95% CIs", x = "Rank (most negative first)", y = "Partial r") + th(10)
vsave(p, F, 1, "ci_no_band", w = 9, h = 4.8)
# v2 coloured by score family, over the null band
p <- ggplot(cv, aes(rank)) + hl() + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey88") +
  geom_line(aes(y = mid), colour = "grey55", linetype = "22") + geom_point(aes(y = partial_r, colour = family), size = 1.4) +
  scale_colour_manual(values = famcol, name = NULL) + facet_wrap(~ region) +
  labs(title = "Ranked associations by score family", subtitle = "Grey band = middle 95% of 2,000 permuted curves; dashed = permuted median.",
       x = "Rank (most negative first)", y = "Partial r") + th(10)
vsave(p, F, 2, "by_family", w = 9, h = 4.8)
# v3 one curve per side (no permuted band: the null was built per region)
d <- res %>% group_by(region, side) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup()
p <- ggplot(d, aes(rank, partial_r, colour = sig)) + hl() + geom_point(size = 1.3) +
  scale_colour_manual(values = tier, name = NULL, drop = FALSE) + facet_grid(region ~ side) +
  labs(title = "Ranked associations by hemisphere", subtitle = "36 scores per panel.", x = "Rank", y = "Partial r") + th(10)
vsave(p, F, 3, "per_side", w = 9, h = 5.5)
# v4 observed minus permuted median, per rank
p <- ggplot(cv, aes(rank)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_ribbon(aes(ymin = lo - mid, ymax = hi - mid), fill = "grey88") +
  geom_point(aes(y = partial_r - mid, colour = region), size = 1.2) +
  scale_colour_manual(values = col, guide = "none") + facet_wrap(~ region) +
  labs(title = "Observed curve minus the permuted median", subtitle = "Below the grey band = more negative than 97.5% of permuted curves at that rank.",
       x = "Rank (most negative first)", y = "Observed − permuted r") + th(10)
vsave(p, F, 4, "minus_null", w = 9, h = 4.8)
# v5 plain: both regions in one panel, lines + bands
p <- ggplot(cv, aes(rank, colour = region, fill = region)) + hl() +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .12, colour = NA) + geom_line(aes(y = partial_r), linewidth = .9) +
  scale_colour_manual(values = col, name = NULL) + scale_fill_manual(values = col, name = NULL) +
  labs(title = "Expanded STRAIN curves against the permutation null", subtitle = "Line = observed; band = middle 95% of permuted curves.",
       x = "Rank (most negative first)", y = "Partial r") + th(10)
vsave(p, F, 5, "plain_overlay", w = 7.5, h = 4.8)

# ---------------- 15 permutation ----------------
F <- "15_strain_expanded_permutation"
nul <- rd("strain_expanded_permutation_null.csv"); ps <- rd("strain_expanded_permutation.csv")
pl <- function(x) ifelse(x < .001, "p < .001", sprintf("p = %.3f", x))
# v1 median r only
p <- ggplot(nul, aes(median_pr)) + geom_histogram(bins = 50, fill = "grey75", colour = "white", linewidth = .2) +
  geom_vline(data = ps, aes(xintercept = median_pr, colour = region), linewidth = 1) +
  geom_text(data = ps, aes(x = median_pr, y = Inf, label = paste0("observed ", sprintf("%.3f", median_pr), "\n", pl(p_median_pr))),
            hjust = -.05, vjust = 1.3, size = 3, colour = "grey15") +
  scale_colour_manual(values = col, guide = "none") + facet_wrap(~ region, ncol = 1) +
  labs(title = "Median association, observed vs 2,000 permutations", x = "Median partial r across 108 models", y = "Permutations") + th(10)
vsave(p, F, 1, "median_only", w = 7.5, h = 5.5)
# v2 null counts as bars (square-root y), observed marked
p <- ggplot(nul, aes(n_sig_neg)) + geom_bar(fill = "grey70", width = .8) +
  geom_vline(data = ps, aes(xintercept = n_sig_neg, colour = region), linewidth = 1) +
  geom_text(data = ps, aes(x = n_sig_neg, y = Inf, label = paste0("observed ", n_sig_neg, "\n", pl(p_n_sig_neg))),
            hjust = 1.08, vjust = 1.3, size = 3, colour = "grey15") +
  scale_colour_manual(values = col, guide = "none") + scale_y_sqrt() + facet_wrap(~ region, ncol = 1) +
  labs(title = "Number of negative p < .05 models, observed vs null", subtitle = "Bars = 2,000 permutations (square-root scale); line = observed.",
       x = "Models with negative r and p < .05 (of 108)", y = "Permutations") + th(10)
vsave(p, F, 2, "count_bars", w = 8, h = 5.5)
# v3 observed vs null 95% range, three statistics
lng <- nul %>% select(region, median_pr, n_sig_neg, n_fdr) %>% pivot_longer(-region, names_to = "stat") %>%
  group_by(region, stat) %>% summarise(lo = quantile(value, .025), hi = quantile(value, .975), .groups = "drop") %>%
  left_join(ps %>% select(region, median_pr, n_sig_neg, n_fdr) %>% pivot_longer(-region, names_to = "stat", values_to = "obs"),
            by = c("region", "stat")) %>%
  mutate(stat = factor(stat, c("median_pr", "n_sig_neg", "n_fdr"),
                       c("Median partial r", "N negative, p < .05", "N FDR-significant")))
p <- ggplot(lng, aes(y = region)) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 3, colour = "grey82") +
  geom_point(aes(x = obs, colour = region), size = 3.2) + scale_colour_manual(values = col, guide = "none") +
  facet_wrap(~ stat, scales = "free_x") +
  labs(title = "Observed statistic against the middle 95% of the null", subtitle = "Grey bar = permutation 2.5th–97.5th percentile.",
       x = NULL, y = NULL) + th(10)
vsave(p, F, 3, "obs_vs_null_range", w = 9, h = 3.2)
# v4 ECDF of the null count
p <- ggplot(nul, aes(n_sig_neg)) + stat_ecdf(geom = "step", colour = "grey35") +
  geom_vline(data = ps, aes(xintercept = n_sig_neg, colour = region), linewidth = 1) +
  geom_text(data = ps, aes(x = n_sig_neg, y = .5, label = paste0("observed ", n_sig_neg, "\n", pl(p_n_sig_neg))),
            hjust = -.08, size = 3, colour = "grey15") +
  scale_colour_manual(values = col, guide = "none") + facet_wrap(~ region) +
  labs(title = "Cumulative null distribution: number significant", x = "Models with negative r and p < .05", y = "Share of permutations") + th(10)
vsave(p, F, 4, "ecdf", w = 9, h = 4.2)
# v5 max |t| null with each observed model's |t|
p <- ggplot(nul, aes(max_abs_t)) + geom_histogram(bins = 50, fill = "grey80", colour = "white", linewidth = .2) +
  geom_vline(data = ps, aes(xintercept = max_abs_t_crit_95), linetype = "22", colour = "grey20") +
  geom_rug(data = res, aes(x = abs(t), colour = p_maxT < .05), length = unit(.08, "npc"), linewidth = .5, inherit.aes = FALSE) +
  scale_colour_manual(values = c(`TRUE` = unname(tier[1]), `FALSE` = "grey55"), labels = c(`TRUE` = "survives max-T", `FALSE` = "does not"), name = "Observed models") +
  facet_wrap(~ region) +
  labs(title = "Familywise threshold from the max-|t| null", subtitle = "Histogram = largest |t| in each permutation; dashed = 95th percentile; ticks = observed |t| for all 108 models.",
       x = "|t|", y = "Permutations") + th(10)
vsave(p, F, 5, "max_t", w = 9, h = 4.5)

# ---------------- 16 housing ----------------
F <- "16_housing_check"
source("analysis/00_data.R")
s <- read.delim("data/nda_raw/strain01.txt", stringsAsFactors = FALSE)[-1, ] %>%
  filter(visit == "T1") %>% distinct(src_subject_id, .keep_all = TRUE)
hv <- c("dhallct", "dhallth", "dhevntct", "dhevntth", "dhdiffct", "dhdiffth")
s[hv] <- lapply(s[hv], as.numeric)
dh <- data_common %>% select(-any_of(hv)) %>% left_join(s[, c("src_subject_id", hv)], by = "src_subject_id")
stopifnot(nrow(dh) == 187, all(complete.cases(dh[, hv])))
base <- c("interview_age", "sex", "puberty_mean", "eTIV")
resid_on <- function(y) as.numeric(scale(residuals(lm(reformulate(base, response = y), data = dh))))
ph <- map_dfr(c("Left.Amygdala", "Total.Hippocampus"), ~ tibble(
  roi = sub("\\.", " ", .x), region = ifelse(grepl("Amyg", .x), "Amygdala", "Hippocampus"),
  sev = dh$dhallth, ct = dh$dhallct, group = factor(dh$phenotype, c("Control", "Anxiety", "Depression")),
  exposed = factor(ifelse(dh$dhallct > 0, "Any housing stressor", "None"), c("None", "Any housing stressor")),
  vol = resid_on(.x)))
ylab <- "Volume, residualized on age, sex,\npuberty, eTIV (z)"
grpcol <- c(Control = "grey45", Anxiety = "#6a4ce2", Depression = "#00b894")
# v1 exposed vs not, within each group
p <- ggplot(ph, aes(group, vol, fill = exposed)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) +
  geom_boxplot(outlier.shape = NA, width = .6, position = position_dodge(.7), colour = "grey30", alpha = .9) +
  geom_point(position = position_jitterdodge(jitter.width = .15, dodge.width = .7), size = .9, alpha = .5, colour = "grey15", show.legend = FALSE) +
  scale_fill_manual(values = c(None = "grey90", `Any housing stressor` = "#257de0"), name = NULL) + facet_wrap(~ roi) +
  labs(title = "Volume with vs without any housing stressor, by group", x = NULL, y = ylab) + th(10)
vsave(p, F, 1, "exposed_by_group", w = 8.5, h = 4.6)
# v2 severity slopes within each group
p <- ggplot(ph, aes(sev, vol, colour = group)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) +
  geom_jitter(width = .25, height = 0, size = 1.2, alpha = .55) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = .9) +
  scale_colour_manual(values = grpcol, name = NULL) + facet_wrap(~ roi) +
  labs(title = "Housing severity and volume within each diagnostic group", x = "STRAIN housing severity", y = ylab) + th(10)
vsave(p, F, 2, "group_slopes", w = 8.5, h = 4.6)
# v3 robustness checks forest (Fisher-z 95% CI)
hc <- rd("housing_check_results.csv") %>% filter(roi %in% c("Left.Amygdala", "Total.Hippocampus")) %>%
  mutate(z = atanh(partial_r), se = 1 / sqrt(n - 3), lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se),
         check = factor(check, rev(sort(unique(check)))), roi = sub("\\.", " ", roi),
         s = factor(ifelse(p < .05, "p < .05", "p ≥ .05"), names(sigcol)))
p <- ggplot(hc, aes(partial_r, check, colour = s, shape = metric)) + refl() +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .45, position = position_dodge(.6)) +
  geom_point(size = 1.9, position = position_dodge(.6)) +
  scale_colour_manual(values = sigcol, name = NULL) + scale_shape_manual(values = c(Count = 16, Severity = 17), name = NULL) +
  facet_wrap(~ roi) +
  labs(title = "Housing association across robustness checks", subtitle = "Partial r with approximate 95% CI (Fisher z, model n).",
       x = "Partial r", y = NULL) + th(9)
vsave(p, F, 3, "robustness_forest", w = 9.5, h = 6.5)
# v4 binned count: 0 / 1 / 2 / 3+
pb <- ph %>% mutate(bin = factor(pmin(ct, 3), 0:3, c("0", "1", "2", "3+")))
nb <- pb %>% count(roi, bin)
p <- ggplot(pb, aes(bin, vol)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) +
  geom_jitter(width = .15, height = 0, size = .9, alpha = .35, colour = "grey30") +
  stat_summary(aes(colour = region), fun.data = mean_cl_normal, size = .5, linewidth = .9) +
  geom_text(data = nb, aes(bin, -Inf, label = paste0("n = ", n)), vjust = -.6, size = 2.9, colour = "grey25") +
  scale_colour_manual(values = col, guide = "none") + facet_wrap(~ roi) +
  labs(title = "Volume by number of housing stressors", subtitle = "Mean and 95% CI within each count bin.",
       x = "Housing stressors (count)", y = ylab) + th(10)
vsave(p, F, 4, "binned_count", w = 8.5, h = 4.6)
# v5 exposure by group + any-vs-none effect across all six ROIs
de <- rd("housing_descriptives.csv") %>% filter(phenotype %in% c("Control", "Anxiety", "Depression")) %>%
  mutate(phenotype = factor(phenotype, c("Control", "Anxiety", "Depression")))
p1 <- ggplot(de, aes(pct_any_housing, fct_rev(phenotype))) + geom_col(fill = "grey70", width = .6) +
  geom_text(aes(label = sprintf("%.0f%%  (n = %d)", pct_any_housing, n)), hjust = -.08, size = 3, colour = "grey15") +
  scale_x_continuous(limits = c(0, 100)) + labs(title = "A. Any housing stressor", x = "% of group", y = NULL) + th(10)
ae <- rd("housing_check_results.csv") %>% filter(check == "4a. Any housing stressor (0/1)", metric == "Count") %>%
  mutate(z = atanh(partial_r), se = 1 / sqrt(n - 3), lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se),
         side = factor(side, c("Total", "Right", "Left")))
p2 <- ggplot(ae, aes(partial_r, side, colour = region)) + refl() +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .5) + geom_point(aes(shape = p < .05), size = 2.4) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  scale_colour_manual(values = col, guide = "none") + facet_wrap(~ region, ncol = 1) +
  labs(title = "B. Any vs none, partial r", x = "Partial r (95% CI)", y = NULL) + th(10)
vsave(p1 + p2 + plot_layout(widths = c(1, 1.1)), F, 5, "exposure_and_effect", w = 10, h = 4.6)
cat("25d done\n")
