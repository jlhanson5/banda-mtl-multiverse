# =============================================================================
# 16_sex_moderation.R  —  Supplementary check: does sex moderate the
# stress-volume association? (Jamie, 2026-12-02: sex as moderator, supplement)
# Run from the project root.
#
# For every primary specification (576 per region), on the common sample:
#   A. Interaction model: volume ~ stress * sex + covariates. Reports the
#      stress x sex coefficient and the sex-specific stress slopes (girls =
#      reference; boys = girls + interaction), all in the standardized units
#      of the primary models.
#   B. Sex-stratified partial r (same specification fitted within girls and
#      within boys, without the sex covariate).
# The common sample is 64% female (119 girls, 68 boys), so the test of the
# interaction has limited power; slopes are reported alongside p-values.
# =============================================================================

source("analysis/00_data.R")
source("analysis/helpers/fns.R")
source("analysis/helpers/paths.R")
d <- data_common
cat("Girls:", sum(d$sex == "F"), " Boys:", sum(d$sex == "M"), "\n")

specs <- grid %>% filter(primary)

# --- A: interaction ---------------------------------------------------------------
inter <- specs %>% split(.$spec_id) %>% map_dfr(function(s) {
  ps  <- prep_spec(s, d)
  fit <- lm(reformulate(c("x_z * sex", ps$rhs), response = "y_z"), data = ps$d)
  b <- coef(fit); V <- vcov(fit); dfr <- fit$df.residual
  ti <- "x_z:sexM"
  bF <- b["x_z"]; seF <- sqrt(V["x_z", "x_z"])
  bM <- b["x_z"] + b[ti]; seM <- sqrt(V["x_z", "x_z"] + V[ti, ti] + 2 * V["x_z", ti])
  tI <- b[ti] / sqrt(V[ti, ti])
  tibble(spec_id = s$spec_id, n = nobs(fit),
         beta_girls = bF, p_girls = 2 * pt(-abs(bF / seF), dfr),
         beta_boys = bM, p_boys = 2 * pt(-abs(bM / seM), dfr),
         beta_interaction = b[ti], p_interaction = 2 * pt(-abs(tI), dfr),
         partial_r_interaction = tI / sqrt(tI^2 + dfr))
}) %>% left_join(specs, by = "spec_id")

# --- B: stratified partial r -----------------------------------------------------
base_spec_covs <- spec_covs
spec_covs <- function(s) setdiff(base_spec_covs(s), "sex")
strat <- map_dfr(c(F = "F", M = "M"), function(g) specs %>% split(.$spec_id) %>%
  map_dfr(function(s) fit_spec(s, d %>% filter(sex == g))) %>%
  transmute(spec_id, group = g, n, partial_r, p))
spec_covs <- base_spec_covs
strat_w <- strat %>% pivot_wider(names_from = group, values_from = c(n, partial_r, p))

res <- inter %>% left_join(strat_w, by = "spec_id")
write.csv(res, out_path("sex_moderation_results.csv"), row.names = FALSE)

sumf <- function(x) summarise(x, n_specs = n(),
  median_beta_girls = median(beta_girls), median_beta_boys = median(beta_boys),
  median_pr_girls = median(partial_r_F), pct_sig_girls = 100 * mean(p_F < .05),
  median_pr_boys = median(partial_r_M), pct_sig_boys = 100 * mean(p_M < .05),
  median_beta_interaction = median(beta_interaction),
  min_p_interaction = min(p_interaction),
  pct_p_interaction_lt_05 = 100 * mean(p_interaction < .05), .groups = "drop")
summ <- bind_rows(res %>% group_by(region) %>% sumf() %>% mutate(side = "All"),
                  res %>% group_by(region, side) %>% sumf()) %>%
  mutate(side = factor(side, c("All", "Left", "Right", "Total"))) %>%
  arrange(region, side) %>% select(region, side, everything())
write.csv(summ, out_path("sex_moderation_summary.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)
