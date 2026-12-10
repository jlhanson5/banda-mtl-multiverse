# =============================================================================
# 09_imputed_covariates.R  —  Supplementary check: multiply imputed covariates
# Run from the project root. Requested by Jamie, 2026-12-02.
#
# The primary multiverse uses complete cases on every covariate (common sample).
# Here, everyone with stress, volumes, age and sex is kept, and the missing
# covariates (race, parental education, puberty) are multiply imputed with
# mice (m = 20; predictive mean matching for puberty, polytomous regression
# for the factors). The imputation model includes stress and the hemispheric
# volumes, as recommended when the analysis model regresses volume on stress.
# Participants without stress, age or sex are not imputed (no exposure data).
#
# Every primary specification is fitted in each imputed dataset and pooled:
#   - beta / SE / p by Rubin's rules, Barnard-Rubin degrees of freedom
#   - partial r by averaging Fisher z across imputations
# The same specifications are refitted on the complete-case sample for
# comparison.
# =============================================================================

source("analysis/00_data.R")
source("analysis/helpers/fns.R")
suppressPackageStartupMessages({ library(mice); library(parallel) })
source("analysis/helpers/paths.R")
M <- 20
n_cores <- max(1, detectCores() - 1)

# --- Imputation ---------------------------------------------------------------
keep <- complete.cases(data_all[, c("stressth", "eTIV", roi_vars, fixed_covs)])
d0   <- data_all[keep, ]
imp_vars <- c("stressth", "Left.Amygdala", "Right.Amygdala", "Left.Hippocampus",
              "Right.Hippocampus", "eTIV", fixed_covs, fork_covs)
to_impute <- c("race_cat", "parent_educ_3level", "puberty_mean")
cat("Kept for imputation:", nrow(d0), " complete-case sample:", nrow(data_common), "\n")
print(colSums(is.na(d0[, imp_vars])))

# Continuous predictors are z-scored for numerical stability (raw volumes are
# on the order of 1e3-1e6 mm^3); only the imputed columns are carried back.
d_imp <- d0[, imp_vars] %>% mutate(across(c(stressth, Left.Amygdala:eTIV, interview_age),
                                          ~ as.numeric(scale(.x))))
meth <- make.method(d_imp)
meth[c("race_cat", "parent_educ_3level")] <- "polyreg"
meth["puberty_mean"] <- "pmm"
imp <- mice(d_imp, m = M, maxit = 20, method = meth, seed = 20261202,
            printFlag = FALSE)
cat("Logged events:", if (is.null(imp$loggedEvents)) 0 else nrow(imp$loggedEvents), "\n")

# Carry the imputed covariates back into the original-scale data
completed <- lapply(seq_len(M), function(i) {
  x <- d0; ci <- complete(imp, i); x[, to_impute] <- ci[, to_impute]; x })

# --- Fit and pool ---------------------------------------------------------------
specs <- grid %>% filter(primary)
pool_spec <- function(s) {
  fits <- bind_rows(lapply(completed, function(x) fit_spec(s, x)))
  q <- fits$beta; u <- fits$se^2; dfcom <- fits$df_resid[1]
  qbar <- mean(q); ubar <- mean(u); b <- var(q); tt <- ubar + (1 + 1 / M) * b
  lambda <- (1 + 1 / M) * b / tt
  df_obs <- (dfcom + 1) / (dfcom + 3) * dfcom * (1 - lambda)
  df <- if (lambda < 1e-12) dfcom else {
    df_old <- (M - 1) / lambda^2; df_old * df_obs / (df_old + df_obs) }
  tval <- qbar / sqrt(tt)
  tibble(spec_id = s$spec_id, beta = qbar, se = sqrt(tt), t = tval, df = df,
         p = 2 * pt(-abs(tval), df), fmi = lambda,
         partial_r = tanh(mean(atanh(fits$partial_r))), n = fits$n[1])
}
RNGkind("L'Ecuyer-CMRG"); set.seed(1)
mi <- bind_rows(mclapply(split(specs, specs$spec_id), pool_spec, mc.cores = n_cores)) %>%
  left_join(specs, by = "spec_id") %>% mutate(analysis = "imputed")
cc <- bind_rows(mclapply(split(specs, specs$spec_id),
                         function(s) fit_spec(s, data_common), mc.cores = n_cores)) %>%
  left_join(specs, by = "spec_id") %>% mutate(analysis = "complete case")
res <- bind_rows(cc, mi)
write.csv(res %>% select(-formula), out_path("imputed_covariates_results.csv"),
          row.names = FALSE)

ref <- cc %>% transmute(spec_id, pr_cc = partial_r, sig_cc = p < .05)
summ <- res %>% left_join(ref, by = "spec_id") %>%
  mutate(side = factor(side, c("Left", "Right", "Total"))) %>%
  group_by(region, side, analysis) %>%
  summarise(n = max(n), n_specs = n(), median_pr = median(partial_r),
            pct_sig = 100 * mean(p < .05),
            max_abs_diff_pr_vs_cc = max(abs(partial_r - pr_cc)),
            n_sig_verdict_differs = sum((p < .05) != sig_cc),
            max_fmi = if (all(is.na(fmi))) NA_real_ else max(fmi, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(region, side, analysis)
write.csv(summ, out_path("imputed_covariates_summary.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)
print(as.data.frame(res %>% group_by(region, analysis) %>%
  summarise(n = max(n), median_pr = median(partial_r), pct_sig = 100 * mean(p < .05),
            .groups = "drop")), digits = 3)
