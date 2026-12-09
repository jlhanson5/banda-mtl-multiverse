# =============================================================================
# 16_iq.R  —  Supplementary check: adjusting for IQ (Jamie, 2026-12-02)
# Run from the project root.
#
# IQ = WASI-II two-subtest Full Scale (FSIQ-2), youth (respondent = Child; the
# file also holds parent WASI scores), T1. The release gives the sum of the
# age-normed Vocabulary and Matrix Reasoning T-scores, not the FSIQ-2
# composite; the sum is a monotone, age-normed equivalent and is entered as a
# covariate. Every primary specification (576 per region) is fitted with and
# without IQ on the same participants.
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
out_dir <- "output"

iq <- read.delim("data/nda_raw/wasi201.txt", stringsAsFactors = FALSE)[-1, ] %>%
  filter(respondent == "Child", visit == "T1") %>%
  distinct(src_subject_id, .keep_all = TRUE) %>%
  transmute(src_subject_id, iq_sumT = suppressWarnings(as.numeric(iqscores_full2sumtscores)))
d <- data_common %>% left_join(iq, by = "src_subject_id") %>% filter(!is.na(iq_sumT))
cat("Common sample:", nrow(data_common), " with IQ:", nrow(d), "\n")
desc <- tibble(n = nrow(d), median_sumT = median(d$iq_sumT),
               r_iq_stress = cor(d$iq_sumT, d$stressth),
               r_iq_total_amygdala = cor(d$iq_sumT, d$Total.Amygdala),
               r_iq_total_hippocampus = cor(d$iq_sumT, d$Total.Hippocampus))
print(desc)

base_spec_covs <- spec_covs
specs <- grid %>% filter(primary)
fit_all <- function(label) specs %>% split(.$spec_id) %>%
  map_dfr(function(s) fit_spec(s, d)) %>% left_join(specs, by = "spec_id") %>%
  mutate(analysis = label)
spec_covs <- base_spec_covs;                                   r0 <- fit_all("without IQ (primary)")
spec_covs <- function(s) c(base_spec_covs(s), "iq_sumT");      r1 <- fit_all("with IQ")
spec_covs <- base_spec_covs
res <- bind_rows(r0, r1)
write.csv(res %>% select(-formula), file.path(out_dir, "iq_results.csv"), row.names = FALSE)

ref <- r0 %>% transmute(spec_id, pr0 = partial_r, sig0 = p < .05)
summ <- bind_rows(
  res %>% group_by(region, analysis) %>% mutate(side = "All"),
  res %>% group_by(region, side, analysis)) %>%
  left_join(ref, by = "spec_id") %>%
  group_by(region, side, analysis) %>%
  summarise(n = max(n), n_specs = n(), median_pr = median(partial_r),
            pct_sig = 100 * mean(p < .05),
            max_abs_diff_pr_vs_primary = max(abs(partial_r - pr0)),
            n_sig_verdict_differs = sum((p < .05) != sig0), .groups = "drop") %>%
  mutate(side = factor(side, c("All", "Left", "Right", "Total"))) %>%
  arrange(region, side, desc(analysis))
write.csv(summ, file.path(out_dir, "iq_summary.csv"), row.names = FALSE)
write.csv(desc, file.path(out_dir, "iq_descriptives.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)
