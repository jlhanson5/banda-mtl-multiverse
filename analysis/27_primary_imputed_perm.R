# =============================================================================
# 27_primary_imputed_perm.R  —  Supplementary: primary multiverse at N = 197
# Run from the project root. Jamie, 2026-12-03: "do 197 for the models different on
# covariates" -> ruled "Full imputed multiverse": all 576 specifications per region at
# N = 197 with imputed covariates, spec-curve figures matching main Figures 1-2, and
# the per-ROI permutation tests.
#
# Imputation is identical to 09_imputed_covariates.R (mice, m = 20, same seed): race,
# parental education and puberty imputed for everyone with stress, volumes, age and sex.
# Each specification is fitted in every imputed dataset (FWL) and pooled by Rubin's
# rules (Barnard-Rubin df); partial r pooled on the Fisher-z scale. The pooled results
# must reproduce 10's imputed results.
#
# Permutation (as 02 / 27): B = 2,000; each permutation shuffles stress once and
# applies the shuffle to every specification in every imputed dataset; pooled p per
# specification; statistics per region and per ROI (median partial r, number of
# specifications negative with p < .05); one-sided p = (1 + #extreme) / (1 + B).
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
suppressPackageStartupMessages({ library(mice); library(parallel) })
out_dir <- "output"; M <- 20; B <- 2000; n_cores <- max(1, detectCores() - 1)

# --- Imputation (identical to 10) -------------------------------------------------------
keep <- complete.cases(data_all[, c("stressth", "eTIV", roi_vars, fixed_covs)])
d0   <- data_all[keep, ]
imp_vars <- c("stressth", "Left.Amygdala", "Right.Amygdala", "Left.Hippocampus",
              "Right.Hippocampus", "eTIV", fixed_covs, fork_covs)
to_impute <- c("race_cat", "parent_educ_3level", "puberty_mean")
d_imp <- d0[, imp_vars] %>% mutate(across(c(stressth, Left.Amygdala:eTIV, interview_age),
                                          ~ as.numeric(scale(.x))))
meth <- make.method(d_imp)
meth[c("race_cat", "parent_educ_3level")] <- "polyreg"
meth["puberty_mean"] <- "pmm"
imp <- mice(d_imp, m = M, maxit = 20, method = meth, seed = 20261202, printFlag = FALSE)
completed <- lapply(seq_len(M), function(i) {
  x <- d0; ci <- complete(imp, i); x[, to_impute] <- ci[, to_impute]; x })
n <- nrow(d0); stopifnot(n == 197)

# --- Precompute per specification ------------------------------------------------------------
specs <- grid %>% filter(primary)
key_of <- function(s) paste(c(spec_covs(s), spec_head_cov(s)), collapse = "+")
specs$key <- map_chr(split(specs, specs$spec_id)[as.character(specs$spec_id)], key_of)
keys <- unique(specs$key)
# Stress (z-scored, by transform) and outcome (after head-size treatment) do not depend on
# the imputed covariates; all 197 rows are complete in every imputed dataset.
pre <- map(split(specs, specs$spec_id)[as.character(specs$spec_id)], function(s) {
  ps <- prep_spec(s, completed[[1]]); stopifnot(nrow(ps$d) == n); list(x = ps$d$x_z, y = ps$d$y_z) })
X2 <- cbind(raw = pre[[which(specs$transform == "raw")[1]]]$x, winsor95 = pre[[which(specs$transform == "winsor95")[1]]]$x)
stopifnot(all(map_lgl(seq_len(nrow(specs)), ~ isTRUE(all.equal(pre[[.x]]$x, unname(X2[, specs$transform[.x]]))))))
QZ <- lapply(keys, function(k) lapply(completed, function(x) qr(model.matrix(reformulate(strsplit(k, "\\+")[[1]]), data = x))))
names(QZ) <- keys
dfk <- map_dbl(QZ, ~ n - .x[[1]]$rank - 1)
grp <- split(seq_len(nrow(specs)), specs$key)          # spec rows by covariate set
RY <- lapply(keys, function(k) lapply(seq_len(M), function(i)
  qr.resid(QZ[[k]][[i]], sapply(grp[[k]], function(j) pre[[j]]$y))))
names(RY) <- keys
tcol <- match(specs$transform, colnames(X2))

pool_all <- function(Xs) {                 # pooled t, df, p, partial r for every specification
  bq <- se <- matrix(NA_real_, nrow(specs), M)
  for (k in keys) {
    j <- grp[[k]]; tj <- tcol[j]
    for (i in seq_len(M)) {
      RX <- qr.resid(QZ[[k]][[i]], Xs); sxx <- colSums(RX^2)
      cr <- crossprod(RX, RY[[k]][[i]])                         # 2 x n_specs in set
      b <- cr[cbind(tj, seq_along(j))] / sxx[tj]
      sse <- colSums(RY[[k]][[i]]^2) - b^2 * sxx[tj]
      bq[j, i] <- b; se[j, i] <- sqrt(sse / dfk[[k]] / sxx[tj])
    }
  }
  dfc <- dfk[specs$key]; u <- se^2
  qbar <- rowMeans(bq); ubar <- rowMeans(u); bv <- apply(bq, 1, var)
  tt <- ubar + (1 + 1 / M) * bv; lambda <- (1 + 1 / M) * bv / tt
  df_obs <- (dfc + 1) / (dfc + 3) * dfc * (1 - lambda)
  df_old <- (M - 1) / pmax(lambda, 1e-12)^2
  df <- ifelse(lambda < 1e-12, dfc, df_old * df_obs / (df_old + df_obs))
  tv <- qbar / sqrt(tt); ti <- bq / se
  list(beta = qbar, t = tv, df = df, p = 2 * pt(-abs(tv), df), fmi = lambda, df_resid = dfc,
       pr = tanh(rowMeans(atanh(ti / sqrt(ti^2 + dfc)))))
}
obs <- pool_all(X2)

# Check against 10's pooled results (lm + Rubin's rules per specification)
ref <- read.csv(file.path(out_dir, "imputed_covariates_results.csv")) %>% filter(analysis == "imputed")
chk <- tibble(spec_id = specs$spec_id, t = obs$t, pr = obs$pr, p = obs$p) %>% inner_join(ref, by = "spec_id")
stopifnot(nrow(chk) == nrow(specs), max(abs(chk$t.x - chk$t.y)) < 1e-6,
          max(abs(chk$pr - chk$partial_r)) < 1e-6, max(abs(chk$p.x - chk$p.y)) < 1e-6)
message("Pooled FWL results reproduce 09_imputed_covariates.R for all ", nrow(chk), " specifications.")

res <- specs %>% select(-key) %>% mutate(beta = obs$beta, t = obs$t, df = obs$df, p = obs$p, fmi = obs$fmi,
  partial_r = obs$pr, df_resid = obs$df_resid, n = n, sample = "imputed")
write.csv(res, file.path(out_dir, "primary_imputed_results.csv"), row.names = FALSE)

# --- Permutations ------------------------------------------------------------------------------
st <- function(pl, by) {
  d <- tibble(region = specs$region, side = specs$side, pr = pl$pr, sig = pl$p < .05 & pl$beta < 0)
  d %>% group_by(across(all_of(by))) %>% summarise(median_pr = median(pr), n_sig_neg = sum(sig),
                                                  n_specs = n(), .groups = "drop")
}
obs_reg <- st(obs, "region"); obs_roi <- st(obs, c("region", "side"))
RNGkind("L'Ecuyer-CMRG"); set.seed(20261202)
perm <- mclapply(seq_len(B), function(b) {
  pl <- pool_all(X2[sample.int(n), , drop = FALSE])
  list(reg = st(pl, "region") %>% mutate(perm = b), roi = st(pl, c("region", "side")) %>% mutate(perm = b),
       curve = tibble(region = specs$region, side = specs$side, pr = pl$pr) %>% group_by(region, side) %>%
         arrange(pr, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup())
}, mc.cores = n_cores, mc.set.seed = TRUE)
reg <- bind_rows(map(perm, "reg")); roi <- bind_rows(map(perm, "roi"))

ptest <- function(o, nl, by) o %>% left_join(nl, by = by, suffix = c("", ".null")) %>%
  group_by(across(all_of(by))) %>% summarise(
    median_pr = first(median_pr), n_sig_neg = first(n_sig_neg), n_specs = first(n_specs),
    null_median_lo = quantile(median_pr.null, .025), null_median_hi = quantile(median_pr.null, .975),
    null_n_sig_95 = quantile(n_sig_neg.null, .95),
    p_median_pr = (1 + sum(median_pr.null <= median_pr)) / (1 + B),
    p_n_sig_neg = (1 + sum(n_sig_neg.null >= n_sig_neg)) / (1 + B), .groups = "drop")
roi_p <- ptest(obs_roi, roi, c("region", "side")); reg_p <- ptest(obs_reg, reg, "region")
env <- bind_rows(map(perm, "curve")) %>% group_by(region, side, rank) %>%
  summarise(lo = quantile(pr, .025), mid = median(pr), hi = quantile(pr, .975), .groups = "drop")
write.csv(roi_p, file.path(out_dir, "permutation_imputed_by_roi_summary.csv"), row.names = FALSE)
write.csv(roi, file.path(out_dir, "permutation_imputed_by_roi_null.csv"), row.names = FALSE)
write.csv(env, file.path(out_dir, "permutation_imputed_by_roi_curve.csv"), row.names = FALSE)
write.csv(reg_p, file.path(out_dir, "permutation_imputed_region_summary.csv"), row.names = FALSE)
print(as.data.frame(reg_p), digits = 3); print(as.data.frame(roi_p), digits = 3)

# --- Figures (same function as main Figures 1-2) ----------------------------------------------
source("analysis/25_figure_speccurve_perm.R")
cap_mi <- paste0("N = 197; race, parental education and puberty imputed (m = 20), pooled by Rubin rules.\n",
                 "Permutation: stress shuffled 2,000 times, each shuffle applied to every specification in every imputation; one-sided p for the median.")
# 95% CI per specification, as in the main figures ("Use the lines version"): Fisher z with
# SE = 1 / sqrt(df_resid - 1), the complete-data SE (as 32_), so it ignores between-imputation variance.
res <- res %>% mutate(pr_ci_low = tanh(atanh(partial_r) - qnorm(.975) / sqrt(df_resid - 1)),
                      pr_ci_high = tanh(atanh(partial_r) + qnorm(.975) / sqrt(df_resid - 1)))
# Jamie, 2026-12-03: "Yes, match them" -> S8-S9 now drawn by 34_supplement_imputed_curves.R in the design of
# main Figures 1-2 (55); this block is retired so it cannot overwrite the locked supplement figures.
if (FALSE) for (rg in c("Amygdala", "Hippocampus")) {
  f <- speccurve_perm(rg, dat = res, ci = "lines", pfx = "permutation_imputed_by_roi", title_sfx = " (N = 197, imputed covariates)", cap = cap_mi)
  ggsave(file.path(out_dir, paste0("figure_speccurve_perm_", tolower(rg), "_imputed.png")), f,
         width = 12.5, height = 8.6, dpi = 300, bg = "white")
}
cat("done\n")
