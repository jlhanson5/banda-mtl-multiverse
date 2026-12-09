# =============================================================================
# 20_strain_expanded.R  —  Supplementary: expanded STRAIN multiverse
# Run from the project root. Jamie, 2026-12-02: vary more of the STRAIN
# scores with a basic, fixed covariate set; supplement only.
#
# Stress measures (count and severity for each):
#   core (6)            total / acute / chronic
#   life domains (10)   housing, education, treatment/health, marital/partner,
#                       financial, legal/crime, other relationships,
#                       guardian/parent relationships, death, life-threatening
#   characteristics (5) interpersonal loss, physical danger, humiliation,
#                       entrapment, role change/reversal
# Work (4% nonzero) and reproduction (0.5% nonzero) domains are omitted:
# too few exposed participants in this sample to estimate an association.
# 36 measures x 3 ROI (left / right / total) = 108 models per region.
#
# Fixed covariates: age, sex, puberty, eTIV (covariate). Raw stress. Common
# sample (N = 187). Benjamini-Hochberg FDR across the 108 models per region.
# This is exploratory: the scores overlap heavily (most r = .5-.9 with total
# severity), so it maps where the association sits, not independent tests.
#
# Permutation inference (Jamie, 2026-12-02: "Yes, add both"), B = 2,000, same
# scheme as 02: each permutation shuffles participants' rows of all 36 scores
# jointly, so the correlations among scores are kept, and refits all 108
# models per region.
#   Overall: median partial r, number of models negative with p < .05, and
#            number with FDR q < .05; one-sided p as in 02.
#   Per model: single-step max-T adjusted p (Westfall & Young, 1993): the
#            share of permutations whose largest |t| across the 108 models in
#            that region is at least the observed |t|. Controls the
#            familywise error rate under the actual dependence among scores.
# =============================================================================

source("analysis/00_data.R")
suppressPackageStartupMessages({ library(ggplot2) })
out_dir <- "output"

s <- read.delim("data/nda_raw/strain01.txt", stringsAsFactors = FALSE)[-1, ] %>%
  filter(visit == "T1") %>% distinct(src_subject_id, .keep_all = TRUE)

core <- c(stressth = "Total", evntth = "Acute", diffth = "Chronic")
core_ct <- c(stressct = "Total", evntct = "Acute", diffct = "Chronic")
dom <- c(dh = "Housing", de = "Education", dt = "Treatment/health",
         dm = "Marital/partner", df = "Financial", dl = "Legal/crime",
         do = "Other relationships", dg = "Guardian/parent relationships",
         dd = "Death", dx = "Life-threatening situations")
chr <- c(ci = "Interpersonal loss", cd = "Physical danger", ch = "Humiliation",
         ce = "Entrapment", cr = "Role change/reversal")
meas <- bind_rows(
  tibble(var = names(core), label = unname(core), family = "Core", metric = "Severity"),
  tibble(var = names(core_ct), label = unname(core_ct), family = "Core", metric = "Count"),
  tibble(var = paste0(names(dom), "allth"), label = unname(dom), family = "Life domain", metric = "Severity"),
  tibble(var = paste0(names(dom), "allct"), label = unname(dom), family = "Life domain", metric = "Count"),
  tibble(var = paste0(names(chr), "allth"), label = unname(chr), family = "Characteristic", metric = "Severity"),
  tibble(var = paste0(names(chr), "allct"), label = unname(chr), family = "Characteristic", metric = "Count"))

# Take every score from the full release file (overwriting any copy in the
# edited file) so all 36 come from one source
s[meas$var] <- lapply(s[meas$var], function(x) suppressWarnings(as.numeric(x)))
d <- data_common %>% select(-any_of(setdiff(meas$var, "stressth"))) %>%
  left_join(s[, c("src_subject_id", setdiff(meas$var, "stressth")), drop = FALSE],
            by = "src_subject_id")
stopifnot(isTRUE(all.equal(as.numeric(d$stressth),
                           s$stressth[match(d$src_subject_id, s$src_subject_id)])))
stopifnot(all(complete.cases(d[, meas$var])))

meas <- meas %>% mutate(
  pct_nonzero = map_dbl(var, ~ 100 * mean(d[[.x]] > 0)),
  r_total_severity = map_dbl(var, ~ cor(d[[.x]], d$stressth)))

covs <- c("interview_age", "sex", "puberty_mean", "eTIV")
res <- crossing(meas, roi = roi_vars) %>% mutate(
  region = ifelse(grepl("Amygdala", roi), "Amygdala", "Hippocampus"),
  side = sub("\\..*", "", roi)) %>%
  mutate(fit = map2(var, roi, function(v, r) {
    dd <- d; dd$x_z <- as.numeric(scale(dd[[v]])); dd$y_z <- as.numeric(scale(dd[[r]]))
    f <- lm(reformulate(c("x_z", covs), response = "y_z"), data = dd)
    tt <- summary(f)$coefficients["x_z", ]; dfr <- f$df.residual
    pr <- tt[3] / sqrt(tt[3]^2 + dfr); se <- 1 / sqrt(dfr - 1)
    tibble(beta = tt[1], t = tt[3], p = tt[4], n = nobs(f), partial_r = pr,
           pr_ci_low = tanh(atanh(pr) - 1.96 * se), pr_ci_high = tanh(atanh(pr) + 1.96 * se))
  })) %>% unnest(fit) %>%
  group_by(region) %>% mutate(p_fdr = p.adjust(p, "BH")) %>% ungroup()

# --- Permutation tests -------------------------------------------------------------
suppressPackageStartupMessages(library(parallel))
RNGkind("L'Ecuyer-CMRG"); set.seed(20261202)
B <- 2000; n_cores <- max(1, detectCores() - 1)
Z  <- model.matrix(reformulate(covs), data = d); qz <- qr(Z)
X  <- as.matrix(d[, meas$var]); Y <- as.matrix(d[, roi_vars])
RY <- qr.resid(qz, Y); dfp <- nrow(d) - ncol(Z) - 1
fwl_all <- function(Xs) {                  # t for every score x ROI pair
  RX <- qr.resid(qz, Xs); sxx <- colSums(RX^2)
  sapply(colnames(RY), function(r) {
    b <- colSums(RX * RY[, r]) / sxx
    e <- RY[, r] - sweep(RX, 2, b, "*")
    b / sqrt(colSums(e^2) / dfp / sxx) })  # rows = scores, cols = ROIs
}
t_obs <- fwl_all(X)
chk <- res %>% mutate(t_fwl = t_obs[cbind(match(var, meas$var), match(roi, roi_vars))])
stopifnot(max(abs(chk$t - chk$t_fwl)) < 1e-8)
message("FWL fits match lm() for all ", nrow(chk), " models.")

reg_of <- ifelse(grepl("Amygdala", roi_vars), "Amygdala", "Hippocampus")
stats_t <- function(tm) {
  p <- 2 * pt(-abs(tm), dfp); pr <- tm / sqrt(tm^2 + dfp)
  map_dfr(unique(reg_of), function(g) {
    k <- reg_of == g; pk <- p[, k]; tk <- tm[, k]
    tibble(region = g, median_pr = median(pr[, k]),
           n_sig_neg = sum(pk < .05 & tk < 0),
           n_fdr = sum(p.adjust(pk, "BH") < .05),
           max_abs_t = max(abs(tk)))
  })
}
obs_st <- stats_t(t_obs)
# each permutation returns its summary stats and its sorted partial r curve
# per region (for the ranked-curve figure); the shuffles are unchanged
perm_out <- mclapply(seq_len(B), function(b) {
  tm <- fwl_all(X[sample.int(nrow(X)), , drop = FALSE])
  pr <- tm / sqrt(tm^2 + dfp)
  list(st = stats_t(tm) %>% mutate(perm = b),
       curve = sapply(unique(reg_of), function(g) sort(as.vector(pr[, reg_of == g]))))
}, mc.cores = n_cores, mc.set.seed = TRUE)
perm_st <- bind_rows(map(perm_out, "st"))
null_curve <- map_dfr(unique(reg_of), function(g) {
  m <- sapply(perm_out, function(o) o$curve[, g])        # rank x perm
  tibble(region = g, rank = seq_len(nrow(m)), lo = apply(m, 1, quantile, .025),
         mid = apply(m, 1, median), hi = apply(m, 1, quantile, .975))
})
write.csv(null_curve, file.path(out_dir, "strain_expanded_null_curve.csv"), row.names = FALSE)

perm_overall <- obs_st %>% select(-max_abs_t) %>%
  left_join(perm_st, by = "region", suffix = c("", ".null")) %>%
  group_by(region, median_pr, n_sig_neg, n_fdr) %>%
  summarise(n_models = length(meas$var) * 3,
            null_median_pr_95 = paste(round(quantile(median_pr.null, c(.025, .975)), 3), collapse = " to "),
            p_median_pr = (1 + sum(median_pr.null <= median_pr)) / (1 + B),
            null_n_sig_neg_95 = quantile(n_sig_neg.null, .95),
            p_n_sig_neg = (1 + sum(n_sig_neg.null >= n_sig_neg)) / (1 + B),
            null_n_fdr_95 = quantile(n_fdr.null, .95),
            p_n_fdr = (1 + sum(n_fdr.null >= n_fdr)) / (1 + B),
            max_abs_t_crit_95 = quantile(max_abs_t, .95), .groups = "drop") %>%
  relocate(n_models, .after = region)
write.csv(perm_overall, file.path(out_dir, "strain_expanded_permutation.csv"), row.names = FALSE)
cat("\n== Permutation tests (B =", B, ")\n"); print(as.data.frame(perm_overall), digits = 3)

write.csv(perm_st, file.path(out_dir, "strain_expanded_permutation_null.csv"), row.names = FALSE)
null_max <- split(perm_st$max_abs_t, perm_st$region)
res <- res %>% mutate(p_maxT = map2_dbl(t, region, ~ (1 + sum(null_max[[.y]] >= abs(.x))) / (1 + B)))
write.csv(res, file.path(out_dir, "strain_expanded_results.csv"), row.names = FALSE)
cat("\nModels with max-T p < .05:\n")
print(res %>% filter(p_maxT < .05) %>% arrange(region, p_maxT) %>%
        select(region, label, metric, side, partial_r, p, p_fdr, p_maxT) %>% as.data.frame(), digits = 3)

summ <- res %>% group_by(region, family, metric) %>%
  summarise(n_models = n(), median_pr = median(partial_r), min_pr = min(partial_r),
            max_pr = max(partial_r), pct_neg = 100 * mean(partial_r < 0),
            pct_p_lt_05 = 100 * mean(p < .05), pct_fdr_lt_05 = 100 * mean(p_fdr < .05),
            n_maxT_lt_05 = sum(p_maxT < .05), .groups = "drop")
write.csv(summ, file.path(out_dir, "strain_expanded_summary.csv"), row.names = FALSE)
write.csv(meas, file.path(out_dir, "strain_expanded_measures.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)
cat("\nOverall:\n"); print(res %>% group_by(region) %>% summarise(
  n = n(), median_pr = median(partial_r), pct_neg = 100 * mean(partial_r < 0),
  pct_p = 100 * mean(p < .05), pct_fdr = 100 * mean(p_fdr < .05)))

# --- Figure (function in strain_expanded_figs.R; FDR only, Jamie 2026-12-03) ----------------
source("analysis/strain_expanded_figs.R")
pl <- strain_dotplot(res, meas)
ggsave(file.path(out_dir, "strain_expanded.png"), pl, width = 10, height = 7.5, dpi = 300)

# --- Figure: permutation nulls -------------------------------------------------------
lab_stat <- c(median_pr = "Median partial r\n(lower = stronger)",
              n_sig_neg = "Models negative with p < .05",
              n_fdr = "Models with FDR q < .05")
nl <- perm_st %>% select(region, perm, all_of(names(lab_stat))) %>%
  pivot_longer(-c(region, perm), names_to = "stat") %>%
  mutate(stat = factor(lab_stat[stat], lab_stat))
ob <- perm_overall %>% select(region, all_of(names(lab_stat)), p_median_pr, p_n_sig_neg, p_n_fdr) %>%
  pivot_longer(all_of(names(lab_stat)), names_to = "stat") %>%
  mutate(p = case_when(stat == "median_pr" ~ p_median_pr, stat == "n_sig_neg" ~ p_n_sig_neg,
                       TRUE ~ p_n_fdr),
         stat = factor(lab_stat[stat], lab_stat),
         lab = sprintf("observed = %s\nperm p = %.3f",
                       ifelse(grepl("Median", stat), sprintf("%.3f", value), sprintf("%.0f", value)), p))
pn <- ggplot(nl, aes(value)) +
  geom_histogram(bins = 40, fill = "grey75", colour = "white", linewidth = .15) +
  geom_vline(data = ob, aes(xintercept = value, colour = region), linewidth = .9) +
  geom_label(data = ob, aes(x = value, y = Inf, label = lab), vjust = 1.15, hjust = -0.05,
             size = 2.6, linewidth = 0, fill = alpha("white", .85), colour = "grey15",
             lineheight = .95) +
  scale_y_continuous(expand = expansion(mult = c(.02, .3))) +
  facet_wrap(region ~ stat, scales = "free", ncol = 3, labeller = label_wrap_gen(multi_line = FALSE, width = 60)) +
  scale_colour_manual(values = c(Amygdala = "#257de0", Hippocampus = "#f47230"), guide = "none") +
  labs(x = NULL, y = "Permutations",
       title = "Expanded STRAIN analysis: observed results vs. permutation null",
       subtitle = paste0("Grey = 2,000 permutations shuffling all 36 scores jointly; coloured line = observed. ",
                         "108 models per region.")) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))
ggsave(file.path(out_dir, "strain_expanded_permutation.png"), pn, width = 9, height = 5, dpi = 300)

# --- Figures: ranked curve with CIs, and heatmap (functions in strain_expanded_figs.R) ---
source("analysis/strain_expanded_figs.R")
ggsave(file.path(out_dir, "strain_expanded_curve.png"), strain_curve(res, null_curve, perm_overall),
       width = 9, height = 5.2, dpi = 300)
# LOCKED 2026-12-03 (Jamie: "Lock all eight"): the supplement version of this figure is drawn by 37_strain_figs_redraw.R; disabled here so a re-run cannot overwrite it.
if (FALSE) ggsave(file.path(out_dir, "strain_expanded_heatmap.png"),
       strain_heatmap(res, meas, sub = "Cell = partial r (age, sex, puberty, eTIV). N = 187."),
       width = 8, height = 10, dpi = 300)
# Jamie, 2026-12-03: heatmap chosen for the main text ("Heatmap (12)"), then "split this one into core (for the
# main manuscript). and then whole things for the supplement": main Figure 4 is now the core forest plot
# (36_figure4_strain_core.R); this full heatmap is a supplementary figure (strain_expanded_heatmap.png).
