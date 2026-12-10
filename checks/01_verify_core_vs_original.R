# Verifies the flipped, standardized pipeline reproduces the original t-values
# for specifications that exist in both (age+sex included, covariate-type head size,
# available-case sample). Partial t is symmetric in OLS, so they must match.
# Race-including specs are excluded: race is now coded with an "Unknown"
# category (2026-12-02), so those models legitimately differ from the original.
suppressPackageStartupMessages({library(dplyr)})
new <- read.csv("output/results/core_multiverse_results.csv") %>% filter(sample=="available", !clinical, transform=="raw", !race, head %in% c("none","eTIV_cov","BrainSegVol_cov","TotalGrayVol_cov")) %>%
  mutate(icv_var = recode(head, none="none", eTIV_cov="EstimatedTotalIntraCranialVol", BrainSegVol_cov="BrainSegVol", TotalGrayVol_cov="TotalGrayVol"))
chk <- function(file, roicol) {
  old <- read.csv(file) %>% filter(include_age_sex, !include_race) %>% rename(roi = !!roicol)
  j <- inner_join(new, old, by = c("roi","icv_var","cat12","race"="include_race","parent_educ"="include_parent_educ","puberty"="include_puberty"))
  cat(file, ": matched", nrow(j), "specs; max |t_new - t_old| =", signif(max(abs(j$t - j$statistic)),3), "; sig agreement", mean(j$significant.x==j$significant.y), "\n")
}
chk("submitted/BANDA_amygdala_stress_multiverse_results.csv", "amygdala_var")
chk("submitted/BANDA_hippocampus_stress_multiverse_results.csv", "hippocampus_var")
