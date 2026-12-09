source("checks/setup.R"); suppressPackageStartupMessages(library(lme4))  # run from project root
d <- data %>% filter(complete.cases(stressth, interview_age, sex, EstimatedTotalIntraCranialVol, puberty_mean)) %>% mutate(zs=as.numeric(scale(stressth)))
for (roi in c("Amygdala","Hippocampus")) {
  L <- d %>% select(src_subject_id, zs, interview_age, sex, EstimatedTotalIntraCranialVol, puberty_mean, Left=paste0("Left.",roi), Right=paste0("Right.",roi)) %>%
    pivot_longer(c(Left,Right), names_to="hemi", values_to="vol") %>% group_by(hemi) %>% mutate(zv=as.numeric(scale(vol))) %>% ungroup()
  m <- lmer(zv ~ zs*hemi + interview_age + sex + scale(EstimatedTotalIntraCranialVol) + puberty_mean + (1|src_subject_id), data=L)
  cf <- summary(m)$coefficients; cat("\n==", roi, " N=", nrow(d), "\n"); print(round(cf[grep("zs",rownames(cf)),],4))
  for (h in c("Left","Right")) { mm <- lm(scale(get(paste0(h,".",roi))) ~ zs + interview_age + sex + scale(EstimatedTotalIntraCranialVol) + puberty_mean, data=d); cat(h, "std beta (vol~stress):", round(coef(summary(mm))["zs",],4), "\n") }
}
