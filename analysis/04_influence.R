# =============================================================================
# 04_influence.R  —  Is the stress-volume association carried by a few
# high-stress participants? (Motivated by the log-stress fork, which weakens
# the effect; relevant to R1.7, R2.3)
# Run from the repository root:  Rscript analysis/04_influence.R
#
#   A. Robust regression: every specification refit with MM-estimation
#      (robustbase::lmrob, default 95% efficiency) and compared with OLS.
#   B. Cook's distance on reference specifications (each ROI; eTIV covariate
#      + all optional covariates; raw stress; no diagnostic group):
#      who exceeds 4/n, where they sit on stress, and the refit without them.
#   C. Trimming: rerun the full multiverse after dropping the top 5% and top
#      10% of stress severity.
#   D. Shape: linear vs natural-spline (3 df) fit of stress in the reference
#      specifications, and a figure of covariate-adjusted volume by stress.
# Common sample (N = 187) throughout.
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
suppressPackageStartupMessages({ library(robustbase); library(splines); library(ggplot2) })

out_dir <- "output"
pr <- function(t, df) t / sqrt(t^2 + df)

ols <- read.csv(file.path(out_dir, "core_multiverse_results.csv")) %>%
  filter(sample == "common")

# --- A. Robust regression across the multiverse ------------------------------
rob <- grid %>% split(.$spec_id) %>% map_dfr(function(s) {
  ps  <- prep_spec(s, data_common)
  f   <- reformulate(c("x_z", ps$rhs), response = "y_z")
  fit <- tryCatch(lmrob(f, data = ps$d, setting = "KS2014"), error = function(e) NULL)
  if (is.null(fit)) return(tibble(spec_id = s$spec_id, rob_beta = NA, rob_t = NA,
                                  rob_p = NA, rob_pr = NA, converged = FALSE))
  ct <- coef(summary(fit))["x_z", ]
  tibble(spec_id = s$spec_id, rob_beta = ct[[1]], rob_t = ct[[3]], rob_p = ct[[4]],
         rob_pr = pr(ct[[3]], fit$df.residual), converged = fit$converged)
}) %>% left_join(ols %>% select(spec_id, region, side, transform, clinical, head,
                                beta, partial_r, p), by = "spec_id")
write.csv(rob, file.path(out_dir, "influence_robust_regression.csv"), row.names = FALSE)

cat("== A. Robust (MM) vs OLS, common sample\n")
cat("non-converged robust fits:", sum(!rob$converged, na.rm = TRUE) + sum(is.na(rob$converged)), "\n")
print(as.data.frame(rob %>% filter(converged) %>% group_by(region, transform) %>% summarise(
  n = n(),
  ols_median_pr = median(partial_r), rob_median_pr = median(rob_pr),
  ols_pct_sig = 100 * mean(p < .05),  rob_pct_sig = 100 * mean(rob_p < .05),
  .groups = "drop")), digits = 3)

# --- B. Cook's distance on reference specifications --------------------------
ref <- grid %>% filter(head == "eTIV_cov", cat12, race, parent_educ, puberty,
                       !clinical, transform == "raw")
n <- nrow(data_common)
cook <- ref %>% split(.$spec_id) %>% map_dfr(function(s) {
  ps  <- prep_spec(s, data_common)
  f   <- reformulate(c("x_z", ps$rhs), response = "y_z")
  fit <- lm(f, data = ps$d)
  cd  <- cooks.distance(fit)
  inf <- cd > 4 / n
  stress_pct <- rank(ps$d$stressth) / n
  fit2 <- lm(f, data = ps$d[!inf, ])
  c1 <- coef(summary(fit))["x_z", ]; c2 <- coef(summary(fit2))["x_z", ]
  tibble(region = s$region, side = s$side,
         n_influential = sum(inf),
         n_infl_top10_stress = sum(inf & stress_pct > .9),
         median_stress_pct_infl = median(stress_pct[inf]),
         pr_all = pr(c1[[3]], fit$df.residual), p_all = c1[[4]],
         pr_drop_infl = pr(c2[[3]], fit2$df.residual), p_drop_infl = c2[[4]],
         max_dfbeta_stress = max(abs(dfbeta(fit)[, "x_z"])))
         # Public copy: the ID and stress score of the most influential participant are not written (NDA data use terms).
})
write.csv(cook, file.path(out_dir, "influence_cooks.csv"), row.names = FALSE)
cat("\n== B. Cook's D (> 4/n) on reference specs (eTIV cov + all covariates, raw)\n")
print(as.data.frame(cook), digits = 3)

# --- C. Trim the highest-stress participants and rerun ----------------------
trim_runs <- map_dfr(c(top5 = .95, top10 = .90), function(q) {
  cut <- quantile(data_common$stressth, q)
  d   <- data_common %>% filter(stressth <= cut)
  run_multiverse(d, paste0("trim_", q)) %>% mutate(cutoff = cut, n_kept = nrow(d))
}, .id = "trim")
trim_summ <- bind_rows(ols %>% mutate(trim = "none"), trim_runs) %>%
  group_by(trim, region, transform) %>%
  summarise(n_kept = max(n), median_pr = median(partial_r),
            pct_sig = 100 * mean(p < .05), pct_neg = 100 * mean(beta < 0),
            .groups = "drop")
write.csv(trim_summ, file.path(out_dir, "influence_trimming.csv"), row.names = FALSE)
cat("\n== C. Trimming top stress (cutoffs:",
    paste(round(quantile(data_common$stressth, c(.95, .90)), 1), collapse = ", "), ")\n")
print(as.data.frame(trim_summ), digits = 3)

# --- D. Shape: linear vs spline ---------------------------------------------
shape <- ref %>% split(.$spec_id) %>% map_dfr(function(s) {
  ps <- prep_spec(s, data_common)
  d  <- ps$d
  lin <- lm(reformulate(c("x_z", ps$rhs), response = "y_z"), data = d)
  spl <- lm(reformulate(c("ns(x_z, 3)", ps$rhs), response = "y_z"), data = d)
  a   <- anova(lin, spl)
  # covariate-adjusted volume for plotting
  adj <- resid(lm(reformulate(ps$rhs, response = "y_z"), data = d))
  tibble(region = s$region, side = s$side, nonlinearity_F = a$F[2],
         nonlinearity_p = a$`Pr(>F)`[2],
         pts = list(tibble(stress = d$stressth, adj_vol = adj)))
})
cat("\n== D. Non-linearity test (natural spline 3 df vs linear), reference specs\n")
print(as.data.frame(shape %>% select(-pts)), digits = 3)
write.csv(shape %>% select(-pts), file.path(out_dir, "influence_shape.csv"), row.names = FALSE)

pts <- shape %>% select(region, side, pts) %>% unnest(pts)
qbins <- pts %>% group_by(region, side) %>%
  mutate(q = ntile(stress, 5)) %>% group_by(region, side, q) %>%
  summarise(stress = median(stress), adj_vol = mean(adj_vol),
            se = sd(adj_vol) / sqrt(n()), .groups = "drop")
p <- ggplot(pts, aes(stress, adj_vol)) +
  geom_point(alpha = .35, size = 1) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#D7263D", se = FALSE) +
  geom_smooth(method = "loess", formula = y ~ x, colour = "grey30",
              linetype = "dashed", se = FALSE, span = .9) +
  geom_errorbar(data = qbins, aes(x = stress, ymin = adj_vol - se, ymax = adj_vol + se),
                inherit.aes = FALSE, colour = "#4A90D9", width = 4) +
  geom_point(data = qbins, aes(stress, adj_vol), colour = "#4A90D9", size = 2) +
  facet_grid(region ~ side) +
  labs(x = "STRAIN total stress severity (raw)",
       y = "Covariate-adjusted volume (z)",
       title = "Stress and volume: linear fit (red), loess (dashed), stress quintile means (blue)",
       subtitle = "Reference specification: eTIV covariate + age, sex, CAT12, race, parental education, puberty") +
  theme_bw(base_size = 10)
# LOCKED 2026-12-03 (Jamie: "Lock all eight"): the supplement version of this figure is drawn by 39_supplement_figs.R; disabled here so a re-run cannot overwrite it.
if (FALSE) ggsave(file.path(out_dir, "influence_shape.png"), p, width = 10, height = 6.5, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_influence.txt"))
