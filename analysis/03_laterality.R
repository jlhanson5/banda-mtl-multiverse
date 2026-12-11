# =============================================================================
# 03_laterality.R  —  Formal test of hemisphere differences (R1.6, R2.1)
# Run from the repository root:  Rscript analysis/03_laterality.R
#
# For every head-size method x covariate set in the primary multiverse
# (6 head-size x 8 covariate sets x 2 clinical x 2 transform = 192 per region; common sample N = 187):
#   diff_i = z(adjusted Left_i) - z(adjusted Right_i)
#   diff ~ z(stress) + covariates (+ head-size covariate)
# The stress coefficient equals beta_Left - beta_Right from the two separate
# hemisphere models (OLS is linear in the outcome and the design is shared).
# Its test is the hemisphere x stress interaction in a within-subject model
# that lets covariate effects differ by hemisphere. Checked against 01 below.
#
# A mixed model (random intercept per participant) is also fit for the
# reference specification (eTIV covariate; CAT12, race, parental education,
# age, sex, puberty; raw stress; no diagnostic group) as a
# cross-check in the form R1 suggested.
# =============================================================================

source("analysis/00_data.R")
source("analysis/helpers/fns.R")
suppressPackageStartupMessages({ library(ggplot2); library(lme4) })

source("analysis/helpers/paths.R")

lat_grid <- grid %>% filter(primary, side == "Left") %>%
  mutate(right_roi = sub("Left", "Right", roi))

lat <- lat_grid %>% split(.$spec_id) %>% map_dfr(function(s) {
  L <- prep_spec(s, data_common)
  R <- prep_spec(s, data_common, roi = s$right_roi)
  d <- L$d; d$diff <- L$d$y_z - R$d$y_z
  fit <- lm(reformulate(c("x_z", L$rhs), response = "diff"), data = d)
  tt  <- tidy(fit, conf.int = TRUE) %>% filter(term == "x_z")
  tibble(region = s$region, head = s$head, cat12 = s$cat12, race = s$race,
         parent_educ = s$parent_educ, puberty = s$puberty,
         clinical = s$clinical, transform = s$transform,
         left_spec = s$spec_id,
         diff_beta = tt$estimate, se = tt$std.error, t = tt$statistic,
         p = tt$p.value, ci_low = tt$conf.low, ci_high = tt$conf.high)
})

# Check: diff_beta == beta_Left - beta_Right from the core multiverse
core <- read.csv(out_path("core_multiverse_results.csv")) %>%
  filter(sample == "common", primary)
key  <- c("region", "head", "cat12", "race", "parent_educ", "puberty",
          "clinical", "transform")
lr   <- core %>% filter(side != "Total") %>%
  select(all_of(key), side, beta) %>%
  pivot_wider(names_from = side, values_from = beta)
chk  <- inner_join(lat, lr, by = key)
stopifnot(nrow(chk) == nrow(lat),
          max(abs(chk$diff_beta - (chk$Left - chk$Right))) < 1e-10)
message("Difference-score betas equal beta_L - beta_R for all ", nrow(chk), " specs.")

lat <- chk %>% rename(beta_left = Left, beta_right = Right)
write.csv(lat, out_path("laterality_tests.csv"), row.names = FALSE)

lat_summ <- lat %>% group_by(region) %>% summarise(
  n_specs          = n(),
  median_beta_L    = median(beta_left),
  median_beta_R    = median(beta_right),
  median_diff      = median(diff_beta),
  diff_range       = paste(round(min(diff_beta), 3), round(max(diff_beta), 3), sep = " to "),
  min_p            = min(p),
  pct_p_lt_05      = 100 * mean(p < .05), .groups = "drop")
write.csv(lat_summ, out_path("laterality_summary.csv"), row.names = FALSE)
cat("\n== Hemisphere difference (beta_L - beta_R) across specifications\n")
print(as.data.frame(lat_summ), digits = 3)

# --- Mixed-model cross-check, reference specification ------------------------
ref <- grid %>% filter(head == "eTIV_cov", cat12, race, parent_educ, puberty,
                       !clinical, transform == "raw", side == "Left")
for (i in seq_len(nrow(ref))) {
  s <- ref[i, ]
  L <- prep_spec(s, data_common)
  R <- prep_spec(s, data_common, roi = sub("Left", "Right", s$roi))
  long <- bind_rows(L$d %>% mutate(hemi = "Left"),
                    R$d %>% mutate(hemi = "Right")) %>%
    mutate(hemi = factor(hemi))
  f <- reformulate(c("x_z * hemi", L$rhs, "(1 | src_subject_id)"), response = "y_z")
  cf <- summary(lmer(f, data = long))$coefficients
  cat("\n", s$region, "mixed model (reference specification): stress x hemi =",
      round(cf["x_z:hemiRight", "Estimate"], 3), ", t =",
      round(cf["x_z:hemiRight", "t value"], 2), "\n")
}

# --- Figure: hemisphere betas and their difference ---------------------------
pd <- lat %>% mutate(rank = ave(diff_beta, region, FUN = function(v) rank(v, ties.method = "first")))
p <- ggplot(pd, aes(rank, diff_beta, colour = p < .05)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0, alpha = .15) +
  geom_point(size = 0.8) +
  facet_wrap(~ region) +
  scale_colour_manual(values = c(`TRUE` = "#D7263D", `FALSE` = "#4A90D9"),
                      labels = c(`TRUE` = "p < .05", `FALSE` = "p ≥ .05"), name = NULL) +
  scale_x_continuous(breaks = NULL) +
  labs(x = "Head-size x covariate specifications (192 per region), ordered",
       y = "β left − β right (95% CI)",
       title = "Formal test of hemisphere differences in the stress association") +
  theme_bw(base_size = 11) + theme(legend.position = "top")
# Disabled: the supplement version of this figure is drawn by 30_supplement_figs.R; disabled here so a re-run cannot overwrite it.
if (FALSE) ggsave(out_path("laterality_differences.png"), p, width = 9, height = 5, dpi = 300)
