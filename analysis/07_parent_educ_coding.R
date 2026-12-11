# =============================================================================
# 07_parent_educ_coding.R  —  Supplementary check: parental education coding
# Run from the project root after 01. In every primary specification that
# includes parental education (288 per region), compares:
#   three  : <=HS/Vocational (n = 8) / Some college (n = 20) / 4-yr+ (n = 159)
#            — the multiverse coding
#   binary : 4-year degree or higher vs less
# Same participants (common sample) for both codings.
# =============================================================================

source("analysis/00_data.R")
source("analysis/helpers/fns.R")
source("analysis/helpers/paths.R")

pe_specs <- grid %>% filter(primary, parent_educ)
codings <- list(
  three  = data_common,
  binary = data_common %>% mutate(parent_educ_3level = factor(
    ifelse(parent_educ_3level == "4-yr or higher", "4-yr or higher", "Less than 4-yr"),
    levels = c("Less than 4-yr", "4-yr or higher"))))

res <- imap_dfr(codings, function(d, coding) {
  pe_specs %>% split(.$spec_id) %>%
    map_dfr(function(s) fit_spec(s, d)) %>%
    left_join(pe_specs, by = "spec_id") %>% mutate(coding = coding)
})
write.csv(res, out_path("parent_educ_coding_results.csv"), row.names = FALSE)

ref <- res %>% filter(coding == "three") %>% transmute(spec_id, pr3 = partial_r, sig3 = p < .05)
summ <- res %>% left_join(ref, by = "spec_id") %>%
  group_by(region, coding) %>%
  summarise(n = max(n), median_pr = median(partial_r), pct_sig = 100 * mean(p < .05),
            max_abs_diff_pr_vs_three = max(abs(partial_r - pr3)),
            n_sig_verdict_differs = sum((p < .05) != sig3), .groups = "drop") %>%
  arrange(region, desc(coding))
write.csv(summ, out_path("parent_educ_coding_summary.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)
