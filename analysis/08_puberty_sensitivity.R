# =============================================================================
# 08_puberty_sensitivity.R  —  Supplementary check: dropping puberty
# Run from the project root. The primary multiverse always adjusts for
# puberty (Jamie, 2026-12-02; R3). This refits every primary specification
# (576 per region) without puberty, on the same participants (common sample),
# and compares the two.
# =============================================================================

source("analysis/00_data.R")
source("analysis/helpers/fns.R")
source("analysis/helpers/paths.R")

specs <- grid %>% filter(primary)
fit_all <- function(g, label) g %>% split(.$spec_id) %>%
  map_dfr(function(s) fit_spec(s, data_common)) %>%
  left_join(g, by = "spec_id") %>% mutate(puberty_adj = label)
res <- bind_rows(fit_all(specs, "with puberty (primary)"),
                 fit_all(specs %>% mutate(puberty = FALSE), "without puberty"))
write.csv(res, out_path("puberty_sensitivity_results.csv"), row.names = FALSE)

ref <- res %>% filter(puberty_adj == "with puberty (primary)") %>%
  transmute(spec_id, pr_in = partial_r, sig_in = p < .05)
summ <- res %>% left_join(ref, by = "spec_id") %>%
  group_by(region, side, puberty_adj) %>%
  summarise(n = max(n), n_specs = n(), median_pr = median(partial_r),
            pct_sig = 100 * mean(p < .05),
            max_abs_diff_pr_vs_primary = max(abs(partial_r - pr_in)),
            n_sig_verdict_differs = sum((p < .05) != sig_in), .groups = "drop") %>%
  mutate(side = factor(side, c("Left", "Right", "Total"))) %>%
  arrange(region, side, puberty_adj)
write.csv(summ, out_path("puberty_sensitivity_summary.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)
