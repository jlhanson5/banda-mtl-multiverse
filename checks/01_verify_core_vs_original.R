# 01_verify_core_vs_original.R — Does reversing the model direction change the t statistics?
# The submitted analysis regressed stress on volume; the revision regresses volume on stress.
# In OLS, the t statistic for two variables, adjusting for the same covariates, is the same
# whichever variable is the outcome. This check refits every submitted specification
# (384 per region, formulas in submitted/) both ways on the current data and compares:
#   (1) stress ~ volume vs volume ~ stress: t should be identical for all 768 models;
#   (2) the refitted t vs the submitted t: identical except in models with puberty, because
#       puberty is now scored from the imaging visit only (it was taken from the first row
#       of an unordered file in the submitted analysis).
# Run from the repository root.
suppressPackageStartupMessages({library(dplyr)})
source("analysis/00_data.R")
tval <- function(f, term, d) { m <- lm(f, data = d); summary(m)$coefficients[term, "t value"] }
for (r in c("amygdala", "hippocampus")) {
  old <- read.csv(sprintf("submitted/BANDA_%s_stress_multiverse_results.csv", r))
  roi <- old[[paste0(r, "_var")]]
  res <- bind_rows(lapply(seq_len(nrow(old)), function(i) {
    f <- as.formula(old$formula_used[i]); v <- all.vars(f)
    d <- data_all[complete.cases(data_all[, v]), ]
    flipped <- reformulate(c("stressth", v[-(1:2)]), response = roi[i])
    data.frame(t_submitted = old$statistic[i], t_stress_outcome = tval(f, roi[i], d),
               t_volume_outcome = tval(flipped, "stressth", d), puberty = old$include_puberty[i])
  }))
  cat(sprintf("%s: %d specifications\n", r, nrow(res)))
  cat(sprintf("  (1) max |t(stress ~ volume) - t(volume ~ stress)| = %.1e\n",
              max(abs(res$t_stress_outcome - res$t_volume_outcome))))
  for (p in c(FALSE, TRUE)) {
    x <- res[res$puberty == p, ]
    cat(sprintf("  (2) %s puberty (%d specs): max |t refitted - t submitted| = %.3g\n",
                if (p) "with" else "without", nrow(x), max(abs(x$t_stress_outcome - x$t_submitted))))
  }
}
