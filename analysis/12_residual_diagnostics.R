# =============================================================================
# 12_residual_diagnostics.R  —  Are the model residuals well behaved?
# Run from the project root after 01. Jamie, 2026-12-02: the skew of stress
# matters for inference only if it shows up in the residuals.
#
# OLS needs no distributional assumption on the predictor. Inference relies on
# (approximately) normal, homoskedastic residuals. For every primary
# specification this records:
#   - Shapiro-Wilk test of the residuals, residual skewness and excess kurtosis
#   - Koenker (studentized) Breusch-Pagan test of heteroskedasticity
#   - the stress p-value with HC3 heteroskedasticity-consistent SEs, vs OLS
# and draws Q-Q and residual-vs-stress plots for the reference specifications.
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
suppressPackageStartupMessages({ library(sandwich); library(ggplot2); library(patchwork) })
out_dir <- "output"

skew <- function(e) mean((e - mean(e))^3) / sd(e)^3
exkurt <- function(e) mean((e - mean(e))^4) / sd(e)^4 - 3
bp_koenker <- function(fit) {
  X <- model.matrix(fit)[, -1, drop = FALSE]
  e2 <- resid(fit)^2
  r2 <- summary(lm(e2 ~ X))$r.squared
  pchisq(length(e2) * r2, df = ncol(X), lower.tail = FALSE)
}

diag_spec <- function(s, df) {
  ps  <- prep_spec(s, df)
  fit <- lm(reformulate(c("x_z", ps$rhs), response = "y_z"), data = ps$d)
  e   <- resid(fit)
  b   <- coef(fit)["x_z"]
  se3 <- sqrt(vcovHC(fit, type = "HC3")["x_z", "x_z"])
  tibble(spec_id = s$spec_id, sw_W = shapiro.test(e)$statistic,
         sw_p = shapiro.test(e)$p.value, resid_skew = skew(e),
         resid_exkurt = exkurt(e), bp_p = bp_koenker(fit),
         p_ols = summary(fit)$coefficients["x_z", 4],
         p_hc3 = 2 * pt(-abs(b / se3), fit$df.residual))
}

specs <- grid %>% filter(primary)
res <- specs %>% split(.$spec_id) %>% map_dfr(function(s) diag_spec(s, data_common)) %>%
  left_join(specs, by = "spec_id")
write.csv(res, file.path(out_dir, "residual_diagnostics_results.csv"), row.names = FALSE)

summ <- res %>% mutate(side = factor(side, c("Left", "Right", "Total"))) %>%
  group_by(region, side, transform) %>%
  summarise(n_specs = n(),
            pct_sw_p_lt_05 = 100 * mean(sw_p < .05), median_sw_W = median(sw_W),
            median_resid_skew = median(resid_skew),
            median_resid_exkurt = median(resid_exkurt),
            pct_bp_p_lt_05 = 100 * mean(bp_p < .05),
            pct_sig_ols = 100 * mean(p_ols < .05), pct_sig_hc3 = 100 * mean(p_hc3 < .05),
            n_verdict_differs = sum((p_ols < .05) != (p_hc3 < .05)),
            .groups = "drop")
write.csv(summ, file.path(out_dir, "residual_diagnostics_summary.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)

# --- Plots for the reference specifications (raw stress) -----------------------
ref <- grid %>% filter(head == "eTIV_cov", cat12, race, parent_educ, puberty,
                       !clinical, transform == "raw")
pd <- map_dfr(split(ref, ref$spec_id), function(s) {
  ps  <- prep_spec(s, data_common)
  fit <- lm(reformulate(c("x_z", ps$rhs), response = "y_z"), data = ps$d)
  tibble(roi = s$roi, stress = ps$d$stressth, resid = rstandard(fit))
}) %>% mutate(roi = gsub("\\.", " ", roi))
p1 <- ggplot(pd, aes(sample = resid)) + stat_qq(size = .7) + stat_qq_line(colour = "red") +
  facet_wrap(~ roi, nrow = 2) + labs(x = "Theoretical quantile", y = "Standardized residual",
                                     title = "A. Normal Q-Q plots of residuals") + theme_bw(base_size = 10)
p2 <- ggplot(pd, aes(stress, resid)) + geom_point(size = .7, alpha = .6) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red") +
  facet_wrap(~ roi, nrow = 2) +
  labs(x = "STRAIN lifetime stressor severity (raw)", y = "Standardized residual",
       title = "B. Residuals vs stress (spread should be even across stress)") + theme_bw(base_size = 10)
ggsave(file.path(out_dir, "residual_diagnostics.png"), p1 / p2, width = 9, height = 9, dpi = 300)
