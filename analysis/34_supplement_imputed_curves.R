# 34_supplement_imputed_curves.R — owner of supplement S13-S14 (were S8-S9): specification curves at N = 197 (imputed covariates)
# in the design of main Figures 1-2 (55). Jamie, 2026-12-03: "Yes, match them". Reads 33's saved pooled results and
# imputed permutation outputs (33 itself is not rerun; its old figure block is retired). Copies to the supplement and
# refreshes the S13-S14 checksums in supplement/LOCKED_figures.csv. Run from the project root.
source("analysis/33_figures_1_2.R")   # fig12(); sourcing draws nothing
sup <- "supplement"
res <- rd("primary_imputed_results.csv") %>% filter(sample == "imputed", primary)
stopifnot(nrow(res) == 1152, all(res$n == 197))
# 95% CI per specification as in 33: Fisher z with the complete-data SE 1 / sqrt(df_resid - 1) (ignores between-imputation variance)
res <- res %>% mutate(pr_ci_low = tanh(atanh(partial_r) - qnorm(.975) / sqrt(df_resid - 1)),
                      pr_ci_high = tanh(atanh(partial_r) + qnorm(.975) / sqrt(df_resid - 1)))
cap_mi <- paste0("N = 197; race, parental education and puberty imputed (m = 20), pooled by Rubin rules.\n",
                 "Permutation: stress shuffled 2,000 times, each shuffle applied to every specification in every imputation; one-sided p for the median.")
lk <- read.csv(file.path(sup, "LOCKED_figures.csv"))
for (rg in c("Amygdala", "Hippocampus")) {
  fn <- paste0("figure_speccurve_perm_", tolower(rg), "_imputed.png")
  ggsave(file.path(o, fn), fig12(rg, dat = res, pfx = "permutation_imputed_by_roi", title_sfx = " (N = 197, imputed covariates)", cap = cap_mi),
         width = 13.5, height = 9.1, dpi = 300, bg = "white")
  file.copy(file.path(o, fn), file.path(sup, fn), overwrite = TRUE)
  i <- which(lk$file == fn); stopifnot(length(i) == 1)
  lk$sha256[i] <- sub(" .*", "", system2("shasum", c("-a", "256", shQuote(file.path(sup, fn))), stdout = TRUE))
  lk$drawn_by[i] <- "analysis/34_supplement_imputed_curves.R"
  cat("Wrote", fn, "\n")
}
write.csv(lk, file.path(sup, "LOCKED_figures.csv"), row.names = FALSE)
