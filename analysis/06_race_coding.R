# =============================================================================
# 06_race_coding.R  —  Supplementary check: does the coding of race matter?
# Run from the project root after 01. Compares, in every primary specification
# that includes race (288 per region):
#   binary   : White vs non-White (Unknown -> missing, so N drops by 7)
#   three    : White / non-White / Unknown or not reported (the multiverse coding)
#   detailed : White / More than one race / Black / Asian / Unknown
# Run twice: on the common sample and on the participants with
# known race, where all three codings use identical people.
# =============================================================================

source("analysis/00_data.R")
source("analysis/helpers/fns.R")
source("analysis/helpers/paths.R")

recode_race <- function(df, coding) {
  df$race_cat <- switch(coding,
    binary   = factor(df$race_binary, levels = 0:1, labels = c("White", "Non-White")),
    three    = droplevels(df$race_cat),
    detailed = droplevels(df$race_detail))
  df
}

race_specs <- grid %>% filter(primary, race)
samples <- list(common = data_common,
                known_race = data_common %>% filter(race_cat != "Unknown/not reported"))

res <- imap_dfr(samples, function(df, sname) {
  map_dfr(c("binary", "three", "detailed"), function(coding) {
    d <- recode_race(df, coding)
    race_specs %>% split(.$spec_id) %>%
      map_dfr(function(s) fit_spec(s, d)) %>%
      left_join(race_specs, by = "spec_id") %>%
      mutate(coding = coding, sample = sname)
  })
})
write.csv(res, out_path("race_coding_results.csv"), row.names = FALSE)

ref3 <- res %>% filter(coding == "three") %>% transmute(sample, spec_id, pr3 = partial_r, sig3 = p < .05)
summ <- res %>% left_join(ref3, by = c("sample", "spec_id")) %>%
  group_by(sample, region, coding) %>%
  summarise(n = paste(unique(range(n)), collapse = "-"),
            median_pr = median(partial_r), pct_sig = 100 * mean(p < .05),
            max_abs_diff_pr_vs_three = max(abs(partial_r - pr3)),
            n_sig_verdict_differs = sum((p < .05) != sig3), .groups = "drop") %>%
  mutate(coding = factor(coding, levels = c("binary", "three", "detailed"))) %>%
  arrange(sample, region, coding)
write.csv(summ, out_path("race_coding_summary.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)
