# Reviewer 2, comment 5: what fraction of BrainSegVol / TotalGrayVol do the ROIs make up?
source("analysis/00_data.R")
d <- data_common
pct <- function(num, den) sprintf("%.2f%% (range %.2f-%.2f)", 100*median(num/den), 100*min(num/den), 100*max(num/den))
cat("Total amygdala / BrainSegVol:", pct(d$Total.Amygdala, d$BrainSegVol), "\n")
cat("Total hippocampus / BrainSegVol:", pct(d$Total.Hippocampus, d$BrainSegVol), "\n")
cat("Total amygdala / TotalGrayVol:", pct(d$Total.Amygdala, d$TotalGrayVol), "\n")
cat("Total hippocampus / TotalGrayVol:", pct(d$Total.Hippocampus, d$TotalGrayVol), "\n")
cat("r(eTIV, BrainSegVol) =", round(cor(d$eTIV, d$BrainSegVol),3), "; r(eTIV, TotalGrayVol) =", round(cor(d$eTIV, d$TotalGrayVol),3), "\n")
