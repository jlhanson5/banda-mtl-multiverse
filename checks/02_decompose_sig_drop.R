# Where does the drop in % significant (submitted 72%/52% -> revised) come from?
suppressPackageStartupMessages({library(dplyr)})
source("analysis/00_data.R")
for (r in c("amygdala","hippocampus")) {
  old <- read.csv(sprintf("submitted/BANDA_%s_stress_multiverse_results.csv", r))
  cat("\n==", r, "\n submitted, all 384:", round(100*mean(old$significant),1),
      "\n submitted, no age+sex (192):", round(100*mean(old$significant[!old$include_age_sex]),1),
      "\n submitted, age+sex only (192):", round(100*mean(old$significant[old$include_age_sex]),1), "\n")
}
new <- read.csv("output/results/core_multiverse_results.csv")
print(new %>% filter(head %in% c("none","eTIV_cov","BrainSegVol_cov","TotalGrayVol_cov")) %>% group_by(region, sample) %>% summarise(pct_sig=round(100*mean(significant),1), med_b=round(median(beta),3), .groups="drop"))
dropped <- data_all %>% filter(!is.na(stressth), !src_subject_id %in% data_common$src_subject_id)
cat("\nDropped from common sample (had stress):", nrow(dropped), "\n missing race:", sum(is.na(dropped$race_binary)), " missing parent ed:", sum(is.na(dropped$parent_educ_3level)), " missing puberty:", sum(is.na(dropped$puberty_mean)), "\n")
cat(" stress severity mean (SD): dropped", round(mean(dropped$stressth),1), "(", round(sd(dropped$stressth),1), ")  kept", round(mean(data_common$stressth),1), "(", round(sd(data_common$stressth),1), ")\n")
print(table(dropped$phenotype))
