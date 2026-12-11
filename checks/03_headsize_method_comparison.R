# Reviewer 1, comment 1: does "partial out head size first" (residual method) lower
# significance compared with entering head size as a covariate?
# Compares, for the SAME head-size measure (eTIV, BrainSegVol, TotalGrayVol):
#   covariate : z(vol) ~ z(stress) + covs + headsize
#   residual  : z(resid(vol ~ headsize)) ~ z(stress) + covs
# plus none and proportion (vol / eTIV). Common sample.
# Run from the project root.

source("analysis/00_data.R")
source("analysis/helpers/fns.R")

d0 <- data_common
cat("r(stress, eTIV) =", round(cor(d0$stressth, d0$eTIV), 3),
    "; r(stress, BrainSegVol) =", round(cor(d0$stressth, d0$BrainSegVol), 3),
    "; r(stress, TotalGrayVol) =", round(cor(d0$stressth, d0$TotalGrayVol), 3), "\n\n")

cov_grid <- grid %>% distinct(roi, region, side, cat12, race, parent_educ, puberty,
                              clinical, transform)
methods <- expand_grid(measure = c("eTIV", "BrainSegVol", "TotalGrayVol"),
                       approach = c("covariate", "residual")) %>%
  bind_rows(tibble(measure = c("none", "eTIV"), approach = c("none", "proportion")))

fit_one <- function(s, measure, approach) {
  ps <- prep_spec(modifyList(s, list(head = "none")), d0)   # covariates + z(stress)
  d  <- ps$d
  y  <- d[[s$roi]]
  if (approach == "residual")   y <- resid(lm(y ~ d[[measure]]))
  if (approach == "proportion") y <- y / d[[measure]]
  d$y_z <- as.numeric(scale(y))
  rhs <- c("x_z", ps$covs, if (approach == "covariate") measure)
  fit <- lm(reformulate(rhs, response = "y_z"), data = d)
  ct  <- coef(summary(fit))["x_z", ]
  c(beta = ct[[1]], t = ct[[3]], p = ct[[4]], df = fit$df.residual)
}

res <- methods %>% pmap_dfr(function(measure, approach) {
  cov_grid %>% split(seq_len(nrow(.))) %>% map_dfr(function(s) {
    r <- fit_one(s, measure, approach)
    tibble(region = s$region, side = s$side, clinical = s$clinical,
           transform = s$transform, measure = measure, approach = approach,
           beta = r[["beta"]], t = r[["t"]], p = r[["p"]],
           partial_r = r[["t"]] / sqrt(r[["t"]]^2 + r[["df"]]))
  })
})
write.csv(res, "output/results/headsize_method_comparison.csv", row.names = FALSE)

summ <- function(x) x %>% summarise(n = n(), median_beta = median(beta),
                                     median_partial_r = median(partial_r),
                                     pct_sig = 100 * mean(p < .05), .groups = "drop")

cat("== All 96 ROI x covariate x clinical x transform combinations per region\n")
print(as.data.frame(res %>% group_by(region, measure, approach) %>% summ()), digits = 3)

cat("\n== Closest to the submitted paper: raw stress, no diagnostic group (24 per cell)\n")
print(as.data.frame(res %>% filter(transform == "raw", !clinical) %>%
                      group_by(region, measure, approach) %>% summ()), digits = 3)

# Paired comparison: same spec, same measure, residual minus covariate
paired <- res %>% filter(approach %in% c("covariate", "residual")) %>%
  select(region, side, clinical, transform, measure, approach, partial_r, p) %>%
  group_by(region, measure, approach) %>% mutate(k = row_number()) %>% ungroup() %>%
  pivot_wider(names_from = approach, values_from = c(partial_r, p))
cat("\n== Residual minus covariate, same spec and measure\n")
print(as.data.frame(paired %>% group_by(region, measure) %>% summarise(
  median_diff_partial_r = median(partial_r_residual - partial_r_covariate),
  sig_covariate_only = sum(p_covariate < .05 & p_residual >= .05),
  sig_residual_only  = sum(p_residual < .05 & p_covariate >= .05),
  .groups = "drop")), digits = 3)
