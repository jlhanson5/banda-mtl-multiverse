# =============================================================================
# 32_strain_expanded_imputed.R  —  Supplementary: expanded STRAIN at N = 197
# Run from the project root. Jamie, 2026-12-03: "For supplement.. Do analyses with
# N=197" -> ruled "Expanded STRAIN at N = 197".
#
# Same 36 scores x 6 ROIs and fixed covariates (age, sex, puberty, eTIV) as
# 20_strain_expanded.R, but on everyone with stress, volumes, age and sex (N = 197).
# The only covariate missing in this model is puberty (3 participants); it is
# multiply imputed with the identical mice call as 10_imputed_covariates.R
# (m = 20, same seed), so the imputed values match Table S-P.
#
# Per model: beta and SE pooled by Rubin's rules (Barnard-Rubin df); partial r
# pooled on the Fisher-z scale. FDR across the 108 models per region.
# Permutations (B = 2,000): each permutation shuffles participants' rows of all 36
# scores jointly; the same shuffle is applied in all 20 imputed datasets and the
# t values are pooled, then the same overall statistics and max-T as in 20.
# =============================================================================

source("analysis/00_data.R")
suppressPackageStartupMessages({ library(ggplot2); library(mice); library(parallel) })
source("analysis/strain_expanded_figs.R")
out_dir <- "output"; M <- 20; B <- 2000; n_cores <- max(1, detectCores() - 1)

# --- Sample and imputation (identical to 10_imputed_covariates.R) -------------------
keep <- complete.cases(data_all[, c("stressth", "eTIV", roi_vars, fixed_covs)])
d0   <- data_all[keep, ]
imp_vars <- c("stressth", "Left.Amygdala", "Right.Amygdala", "Left.Hippocampus",
              "Right.Hippocampus", "eTIV", fixed_covs, fork_covs)
d_imp <- d0[, imp_vars] %>% mutate(across(c(stressth, Left.Amygdala:eTIV, interview_age),
                                          ~ as.numeric(scale(.x))))
meth <- make.method(d_imp)
meth[c("race_cat", "parent_educ_3level")] <- "polyreg"
meth["puberty_mean"] <- "pmm"
imp <- mice(d_imp, m = M, maxit = 20, method = meth, seed = 20261202, printFlag = FALSE)
pub <- sapply(seq_len(M), function(i) complete(imp, i)$puberty_mean)   # n x M
stopifnot(nrow(d0) == 197, sum(is.na(d0$puberty_mean)) == 3,
          all(pub[!is.na(d0$puberty_mean), ] == d0$puberty_mean[!is.na(d0$puberty_mean)]))

# --- The 36 scores (as in 20) ----------------------------------------------------------
s <- read.delim("data/nda_raw/strain01.txt", stringsAsFactors = FALSE)[-1, ] %>%
  filter(visit == "T1") %>% distinct(src_subject_id, .keep_all = TRUE)
meas <- read.csv(file.path(out_dir, "strain_expanded_measures.csv")) %>% select(var, label, family, metric)
s[meas$var] <- lapply(s[meas$var], function(x) suppressWarnings(as.numeric(x)))
d <- d0 %>% select(-any_of(setdiff(meas$var, "stressth"))) %>%
  left_join(s[, c("src_subject_id", setdiff(meas$var, "stressth"))], by = "src_subject_id")
stopifnot(all(complete.cases(d[, meas$var])), isTRUE(all.equal(as.numeric(d$stressth),
          s$stressth[match(d$src_subject_id, s$src_subject_id)])))

# --- FWL fits in each imputed dataset, pooled -------------------------------------------
X <- scale(as.matrix(d[, meas$var])); Y <- scale(as.matrix(d[, roi_vars]))
covs <- c("interview_age", "sex", "puberty_mean", "eTIV")
Zs <- lapply(seq_len(M), function(i) { x <- d; x$puberty_mean <- pub[, i]
  qr(model.matrix(reformulate(covs), data = x)) })
dfcom <- nrow(d) - Zs[[1]]$rank - 1
RYs <- lapply(Zs, function(qz) qr.resid(qz, Y))
fwl_bse <- function(qz, RY, Xs) {           # beta and SE for every score x ROI pair
  RX <- qr.resid(qz, Xs); sxx <- colSums(RX^2)
  b <- crossprod(RX, RY) / sxx
  sse <- outer(rep(1, ncol(RX)), colSums(RY^2)) - b^2 * sxx
  list(b = b, se = sqrt(sse / dfcom / sxx))
}
pool_mi <- function(Xs) {                      # Rubin's rules, elementwise over the 36 x 6 matrices
  f <- lapply(seq_len(M), function(i) fwl_bse(Zs[[i]], RYs[[i]], Xs))
  q <- simplify2array(lapply(f, `[[`, "b")); u <- simplify2array(lapply(f, `[[`, "se"))^2
  qbar <- apply(q, 1:2, mean); ubar <- apply(u, 1:2, mean); bv <- apply(q, 1:2, var)
  tt <- ubar + (1 + 1 / M) * bv; lambda <- (1 + 1 / M) * bv / tt
  df_obs <- (dfcom + 1) / (dfcom + 3) * dfcom * (1 - lambda)
  df_old <- (M - 1) / pmax(lambda, 1e-12)^2
  df <- ifelse(lambda < 1e-12, dfcom, df_old * df_obs / (df_old + df_obs))
  tv <- qbar / sqrt(tt); pr_i <- q / sqrt(u) ; pr_i <- pr_i / sqrt(pr_i^2 + dfcom)
  list(t = tv, df = df, p = 2 * pt(-abs(tv), df), fmi = lambda, pr = tanh(apply(atanh(pr_i), 1:2, mean)))
}
obs <- pool_mi(X)

# Check: one imputation's FWL t matches lm(); one model's pooled t matches mice::pool
x1 <- d; x1$puberty_mean <- pub[, 1]; x1$x_z <- X[, "stressct"]; x1$y_z <- Y[, "Left.Amygdala"]
f1 <- lm(reformulate(c("x_z", covs), "y_z"), data = x1)
stopifnot(abs(summary(f1)$coefficients["x_z", 3] - with(fwl_bse(Zs[[1]], RYs[[1]], X), (b / se)["stressct", "Left.Amygdala"])) < 1e-8)
dl <- lapply(seq_len(M), function(i) { x <- d; x$puberty_mean <- pub[, i]
  x$x_z <- X[, "stressct"]; x$y_z <- Y[, "Left.Amygdala"]; x })
mp <- summary(pool(as.mira(lapply(dl, function(x) lm(reformulate(c("x_z", covs), "y_z"), data = x)))))
stopifnot(abs(mp$statistic[mp$term == "x_z"] - obs$t["stressct", "Left.Amygdala"]) < 1e-8)
message("FWL fits match lm(); pooled t matches mice::pool.")

se_z <- 1 / sqrt(dfcom - 1)
res <- crossing(meas, roi = roi_vars) %>% mutate(
  region = ifelse(grepl("Amygdala", roi), "Amygdala", "Hippocampus"), side = sub("\\..*", "", roi),
  ix = cbind(match(var, meas$var), match(roi, roi_vars)),
  t = obs$t[ix], df = obs$df[ix], p = obs$p[ix], fmi = obs$fmi[ix], partial_r = obs$pr[ix],
  pr_ci_low = tanh(atanh(partial_r) - 1.96 * se_z), pr_ci_high = tanh(atanh(partial_r) + 1.96 * se_z),
  n = nrow(d)) %>% select(-ix) %>%
  group_by(region) %>% mutate(p_fdr = p.adjust(p, "BH")) %>% ungroup()

# --- Permutations ----------------------------------------------------------------------
reg_of <- ifelse(grepl("Amygdala", roi_vars), "Amygdala", "Hippocampus")
stats_pool <- function(pl) map_dfr(unique(reg_of), function(g) {
  k <- reg_of == g; pk <- pl$p[, k]; tk <- pl$t[, k]
  tibble(region = g, median_pr = median(pl$pr[, k]), n_sig_neg = sum(pk < .05 & tk < 0),
         n_fdr = sum(p.adjust(pk, "BH") < .05), max_abs_t = max(abs(tk)))
})
obs_st <- stats_pool(obs)
RNGkind("L'Ecuyer-CMRG"); set.seed(20261202)
perm_out <- mclapply(seq_len(B), function(b) {
  pl <- pool_mi(X[sample.int(nrow(X)), , drop = FALSE])
  list(st = stats_pool(pl) %>% mutate(perm = b),
       curve = sapply(unique(reg_of), function(g) sort(as.vector(pl$pr[, reg_of == g]))))
}, mc.cores = n_cores, mc.set.seed = TRUE)
perm_st <- bind_rows(map(perm_out, "st"))
null_curve <- map_dfr(unique(reg_of), function(g) {
  m <- sapply(perm_out, function(o) o$curve[, g])
  tibble(region = g, rank = seq_len(nrow(m)), lo = apply(m, 1, quantile, .025),
         mid = apply(m, 1, median), hi = apply(m, 1, quantile, .975))
})
perm_overall <- obs_st %>% select(-max_abs_t) %>%
  left_join(perm_st, by = "region", suffix = c("", ".null")) %>%
  group_by(region, median_pr, n_sig_neg, n_fdr) %>%
  summarise(n_models = nrow(meas) * 3,
            null_median_pr_95 = paste(round(quantile(median_pr.null, c(.025, .975)), 3), collapse = " to "),
            p_median_pr = (1 + sum(median_pr.null <= median_pr)) / (1 + B),
            null_n_sig_neg_95 = quantile(n_sig_neg.null, .95),
            p_n_sig_neg = (1 + sum(n_sig_neg.null >= n_sig_neg)) / (1 + B),
            null_n_fdr_95 = quantile(n_fdr.null, .95),
            p_n_fdr = (1 + sum(n_fdr.null >= n_fdr)) / (1 + B),
            max_abs_t_crit_95 = quantile(max_abs_t, .95), .groups = "drop") %>%
  relocate(n_models, .after = region)
null_max <- split(perm_st$max_abs_t, perm_st$region)
res <- res %>% mutate(p_maxT = map2_dbl(t, region, ~ (1 + sum(null_max[[.y]] >= abs(.x))) / (1 + B)))

write.csv(res, file.path(out_dir, "strain_expanded_imputed_results.csv"), row.names = FALSE)
write.csv(perm_overall, file.path(out_dir, "strain_expanded_imputed_permutation.csv"), row.names = FALSE)
write.csv(null_curve, file.path(out_dir, "strain_expanded_imputed_null_curve.csv"), row.names = FALSE)

# --- Comparison with N = 187 ---------------------------------------------------------------
cc <- read.csv(file.path(out_dir, "strain_expanded_results.csv"))
ccp <- read.csv(file.path(out_dir, "strain_expanded_permutation.csv"))
cmp_models <- res %>% select(var, roi, region, pr_mi = partial_r, p_mi = p, fdr_mi = p_fdr, maxT_mi = p_maxT) %>%
  inner_join(cc %>% select(var, roi, pr_cc = partial_r, p_cc = p, fdr_cc = p_fdr, maxT_cc = p_maxT), by = c("var", "roi"))
stopifnot(nrow(cmp_models) == 216)
side_by_side <- function(pc, x, n) pc %>% transmute(region, sample = x, N = n, median_pr, p_median_pr,
  n_sig_neg, p_n_sig_neg, n_fdr, p_n_fdr)
comparison <- bind_rows(side_by_side(ccp, "complete case", 187), side_by_side(perm_overall, "imputed puberty", 197)) %>%
  left_join(bind_rows(cc %>% group_by(region) %>% summarise(n_maxT = sum(p_maxT < .05)) %>% mutate(sample = "complete case"),
                      res %>% group_by(region) %>% summarise(n_maxT = sum(p_maxT < .05)) %>% mutate(sample = "imputed puberty")),
            by = c("region", "sample")) %>% arrange(region, sample)
agree <- cmp_models %>% group_by(region) %>% summarise(
  max_abs_diff_pr = max(abs(pr_mi - pr_cc)), median_diff_pr = median(pr_mi - pr_cc),
  n_p05_differs = sum((p_mi < .05) != (p_cc < .05)), n_fdr_differs = sum((fdr_mi < .05) != (fdr_cc < .05)),
  n_maxT_differs = sum((maxT_mi < .05) != (maxT_cc < .05)), max_fmi = max(res$fmi[res$region == first(region)]))
write.csv(comparison, file.path(out_dir, "strain_expanded_imputed_comparison.csv"), row.names = FALSE)
write.csv(agree, file.path(out_dir, "strain_expanded_imputed_agreement.csv"), row.names = FALSE)
print(as.data.frame(comparison), digits = 3); print(as.data.frame(agree), digits = 3)
cat("\nmax-T survivors at N = 197:\n")
print(res %>% filter(p_maxT < .05) %>% arrange(region, p_maxT) %>%
        select(region, label, metric, side, partial_r, p, p_fdr, p_maxT) %>% as.data.frame(), digits = 3)

# --- Figures (same functions as the N = 187 figures) ------------------------------------------
ggsave(file.path(out_dir, "strain_expanded_imputed_heatmap.png"),
       strain_heatmap(res, meas, title = "Expanded STRAIN analysis at N = 197 (puberty imputed): every score x ROI",
                      sub = "Cell = pooled partial r (age, sex, puberty, eTIV); puberty imputed for 3 participants (m = 20)."),
       width = 8, height = 10, dpi = 300)
ggsave(file.path(out_dir, "strain_expanded_imputed_curve.png"),
       strain_curve(res, null_curve, perm_overall,
                    title = "Expanded STRAIN analysis at N = 197 (puberty imputed): ranked results vs. chance"),
       width = 9, height = 5.2, dpi = 300)
