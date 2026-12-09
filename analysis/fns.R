# =============================================================================
# fns.R  —  Specification grid and model-building helpers shared by the
# revised analysis scripts. Sourced after 00_data.R.
# =============================================================================

suppressPackageStartupMessages({ library(broom) })

# All six head-size treatments are in the primary multiverse. BrainSegVol and
# TotalGrayVol are kept because they are common in published work.
head_primary <- c("none", "eTIV_cov", "proportion", "residual",
                  "BrainSegVol_cov", "TotalGrayVol_cov")
head_sens    <- character(0)   # no sensitivity-only levels at present

grid <- expand_grid(
  roi         = roi_vars,
  head        = c(head_primary, head_sens),
  cat12       = c(FALSE, TRUE),
  race        = c(FALSE, TRUE),
  parent_educ = c(FALSE, TRUE),
  # Puberty always adjusted (Jamie, 2026-12-02; R3); puberty-free results
  # are a supplementary sensitivity analysis (08_puberty_sensitivity.R)
  puberty     = TRUE,
  clinical    = c(FALSE, TRUE),         # diagnostic group (R1.8, R2.7)
  # Stress as-is or winsorized at the 95th percentile (Jamie, 2026-12-02:
  # "raw and winsorized. no log"); log(x + 1) is in the 05 supplement
  transform   = c("raw", "winsor95")  # stress as-is, or
                                              # capped at the 95th pct (R1.7)
) %>%
  mutate(
    region  = ifelse(grepl("Amygdala", roi), "Amygdala", "Hippocampus"),
    side    = sub("\\..*", "", roi),
    primary = head %in% head_primary,
    # Head-size family (Jamie, 2026-12-02): volume relative to intracranial
    # size (or unadjusted) vs relative to brain tissue
    head_family = ifelse(head %in% c("BrainSegVol_cov", "TotalGrayVol_cov"),
                         "Brain tissue", "None / intracranial (eTIV)"),
    spec_id = row_number()
  )

spec_covs <- function(s) c(fixed_covs,
                           if (s$cat12)       "CAT12_Grade",
                           if (s$race)        "race_cat",
                           if (s$parent_educ) "parent_educ_3level",
                           if (s$puberty)     "puberty_mean",
                           if (s$clinical)    "phenotype")

spec_head_cov <- function(s) switch(s$head, eTIV_cov = "eTIV",
                                    BrainSegVol_cov = "BrainSegVol",
                                    TotalGrayVol_cov = "TotalGrayVol", NULL)

# Head-size treatment of the outcome volume (applied within the model sample)
adjust_volume <- function(y, etiv, head) switch(head,
  proportion = y / etiv,
  residual   = resid(lm(y ~ etiv)),
  y)

# Stress transformations. "raw" and "log" are the multiverse forks; the rest
# are tail-handling alternatives used in 05_tail_alternatives.R (all keep N).
#   winsor95/90 : cap at the 95th/90th percentile of the model sample
#   rankit      : rank-based inverse-normal transform
#   tertile/quintile : ordinal group (1..k) entered as a linear trend
#   top20       : top stress quintile (1) vs everyone else (0)
transform_stress <- function(x, transform) switch(transform,
  raw      = x,
  log      = log1p(x),
  winsor95 = pmin(x, quantile(x, .95)),
  winsor90 = pmin(x, quantile(x, .90)),
  rankit   = qnorm((rank(x) - .5) / length(x)),
  tertile  = as.numeric(dplyr::ntile(x, 3)),
  quintile = as.numeric(dplyr::ntile(x, 5)),
  top20    = as.numeric(dplyr::ntile(x, 5) == 5),
  stop("unknown transform: ", transform))

# Build the analysis frame for one specification: complete cases, outcome
# volume after head-size treatment and z-scoring, z-scored stress.
prep_spec <- function(s, df, stress_var = "stressth", transform = s$transform,
                      roi = s$roi) {
  covs     <- spec_covs(s)
  head_cov <- spec_head_cov(s)
  needed   <- unique(c(stress_var, roi, "eTIV", covs, head_cov))
  d <- df[complete.cases(df[, needed]), ]
  x <- d[[stress_var]]
  x <- transform_stress(x, transform)
  d$y_z <- as.numeric(scale(adjust_volume(d[[roi]], d$eTIV, s$head)))
  d$x_z <- as.numeric(scale(x))
  list(d = d, covs = covs, head_cov = head_cov,
       rhs = c(covs, head_cov))
}

fit_spec <- function(s, df, stress_var = "stressth", transform = s$transform) {
  ps  <- prep_spec(s, df, stress_var, transform)
  f   <- reformulate(c("x_z", ps$rhs), response = "y_z")
  fit <- lm(f, data = ps$d)
  tt  <- tidy(fit, conf.int = TRUE) %>% filter(term == "x_z")
  dfr <- fit$df.residual
  pr  <- tt$statistic / sqrt(tt$statistic^2 + dfr)
  # Fisher-z 95% CI for a partial correlation: SE = 1 / sqrt(n - k - 3),
  # where k = number of covariates; n - k - 3 = df_resid - 1
  pr_se <- 1 / sqrt(dfr - 1)
  tibble(spec_id = s$spec_id, beta = tt$estimate, se = tt$std.error,
         t = tt$statistic, p = tt$p.value, ci_low = tt$conf.low,
         ci_high = tt$conf.high, n = nobs(fit), df_resid = dfr,
         partial_r = pr,
         pr_ci_low  = tanh(atanh(pr) - qnorm(.975) * pr_se),
         pr_ci_high = tanh(atanh(pr) + qnorm(.975) * pr_se),
         formula = paste(deparse(f), collapse = ""))
}

run_multiverse <- function(df, sample_label, ...) {
  grid %>% split(.$spec_id) %>%
    map_dfr(function(s) fit_spec(s, df, ...)) %>%
    left_join(grid, by = "spec_id") %>%
    mutate(sample = sample_label, significant = p < .05)
}
