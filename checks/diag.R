source("checks/setup.R")  # run from project root
cat("nrow data:", nrow(data), " dup ids:", sum(duplicated(data$src_subject_id)), "\n")
cat("CAT12 summary:\n"); print(summary(data$CAT12_Grade)); cat("CAT12 class:", class(data$CAT12_Grade), " n unique:", length(unique(data$CAT12_Grade)), "\n")
cat("Missingness:\n"); print(sapply(data[,c("stressth","stressct","interview_age","sex","CAT12_Grade","race_binary","parent_educ_3level","puberty_mean","EstimatedTotalIntraCranialVol")], function(x) sum(is.na(x))))
cat("sex table:\n"); print(table(data$sex, useNA="a"))
cat("CAT12 cor with vols/stress:\n"); print(round(cor(data[,c("CAT12_Grade","Left.Amygdala","Right.Amygdala","Left.Hippocampus","Right.Hippocampus","stressth")], use="pair"),3))
st <- c("stressct","stressth","evntct","diffct","evntth","diffth")
cat("STRAIN skew/kurt:\n"); sk <- function(x){x<-x[!is.na(x)];m<-mean(x);c(skew=mean((x-m)^3)/sd(x)^3, kurt=mean((x-m)^4)/sd(x)^4-3, min=min(x), max=max(x), n=length(x))}
print(round(sapply(data[,st], sk),2))
cat("STRAIN correlations:\n"); print(round(cor(data[,st],use="pair"),3))
cat("Volume L-R corr: amyg", round(cor(data$Left.Amygdala,data$Right.Amygdala),3), " hipp", round(cor(data$Left.Hippocampus,data$Right.Hippocampus),3), "\n")
cat("SD volumes:\n"); print(round(sapply(data[,c("Left.Amygdala","Right.Amygdala","Total.Amygdala","Left.Hippocampus","Right.Hippocampus","Total.Hippocampus")],sd),1))
# N per covariate set
f <- function(v) sum(complete.cases(data[,c("stressth","Left.Amygdala",v)]))
cat("N: none", f(NULL), " age+sex", f(c("interview_age","sex")), " +race", f(c("interview_age","sex","race_binary")), " +peduc", f(c("interview_age","sex","parent_educ_3level")), " +pub", f(c("interview_age","sex","puberty_mean")), " +cat12", f(c("interview_age","sex","CAT12_Grade")), " all", f(c("interview_age","sex","race_binary","parent_educ_3level","puberty_mean","CAT12_Grade")), "\n")
# Check CAT12 pair identity in shipped results
r <- read.csv("submitted/BANDA_amygdala_stress_multiverse_results.csv")
k <- r %>% mutate(key=paste(amygdala_var,icv_var,include_age_sex,include_race,include_parent_educ,include_puberty)) %>% select(key,cat12,estimate,statistic) %>% pivot_wider(names_from=cat12, values_from=c(estimate,statistic))
cat("Amyg CAT12 pairs: max |diff beta|", max(abs(k$estimate_TRUE-k$estimate_FALSE)), " median |diff t|", median(abs(k$statistic_TRUE-k$statistic_FALSE)), " n identical to 4dp:", sum(round(k$estimate_TRUE,4)==round(k$estimate_FALSE,4)), "\n")
# reproduce
m <- lm(stressth ~ Left.Amygdala + interview_age + sex + CAT12_Grade, data=data); print(tidy(m)); cat("N used", nobs(m), "\n")
m0 <- lm(stressth ~ Left.Amygdala + interview_age + sex, data=data); print(tidy(m0)[2,]); cat("N", nobs(m0),"\n")
