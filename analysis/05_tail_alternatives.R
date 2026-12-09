# =============================================================================
# 05_tail_alternatives.R  —  Handling the high-stress tail WITHOUT dropping
# participants (follow-up to 04_influence.R, where trimming cost power)
# Run from the repository root:  Rscript analysis/05_tail_alternatives.R
#
# Every alternative keeps the full common sample (N = 187):
#   raw, winsor95     the two multiverse forks (for reference)
#   log               log(x + 1); dropped from the main multiverse (Jamie, 2026-12-02)
#   winsor90          stress capped at the 90th percentile
#   rankit            rank-based inverse-normal transform (no tail leverage)
#   tertile/quintile  stress groups entered as an ordered linear trend
#   top20             top stress quintile vs everyone else
# Each is run over the multiverse's ROI x head-size x covariate x clinical
# specifications (288 per region), so results are directly comparable.
#
# Plus a leave-one-out check on the reference specifications: refit with each
# participant removed in turn, to show how far any single person moves r / p.
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
suppressPackageStartupMessages(library(ggplot2))

out_dir <- "output"
alts <- c("raw", "log", "winsor95", "winsor90", "rankit", "tertile", "quintile", "top20")

base <- grid %>% filter(transform == "raw")
res <- map_dfr(alts, function(tr) {
  base %>% split(.$spec_id) %>%
    map_dfr(function(s) fit_spec(s, data_common, transform = tr)) %>%
    left_join(base %>% select(-transform), by = "spec_id") %>%
    mutate(stress_version = tr)
})
write.csv(res, file.path(out_dir, "tail_alternatives_results.csv"), row.names = FALSE)

# Sanity: raw and log reproduce the core multiverse exactly
core <- read.csv(file.path(out_dir, "core_multiverse_results.csv")) %>%
  filter(sample == "common") %>% select(roi, head, cat12, race, parent_educ,
                                        puberty, clinical, transform, partial_r)
chk <- res %>% filter(stress_version %in% c("raw", "winsor95")) %>%
  inner_join(core, by = c("roi", "head", "cat12", "race", "parent_educ", "puberty",
                          "clinical", "stress_version" = "transform"),
             suffix = c("", ".core"))
stopifnot(nrow(chk) == 2 * nrow(base),
          max(abs(chk$partial_r - chk$partial_r.core)) < 1e-12)
message("raw/winsor95 reproduce core results for ", nrow(chk), " specs.")

lab <- c(raw = "Raw (reference)", log = "log(x + 1)", winsor95 = "Winsorized 95th",
         winsor90 = "Winsorized 90th", rankit = "Rank-based normal",
         tertile = "Tertiles (trend)", quintile = "Quintiles (trend)",
         top20 = "Top 20% vs rest")
summ <- res %>% group_by(region, stress_version) %>% summarise(
  n = max(n), median_pr = median(partial_r),
  q25_pr = quantile(partial_r, .25), q75_pr = quantile(partial_r, .75),
  pct_neg = 100 * mean(partial_r < 0), pct_sig = 100 * mean(p < .05),
  .groups = "drop") %>%
  mutate(stress_version = factor(stress_version, levels = alts, labels = lab[alts])) %>%
  arrange(region, stress_version)
write.csv(summ, file.path(out_dir, "tail_alternatives_summary.csv"), row.names = FALSE)
cat("\n== Tail-handling alternatives, all N = 187 (288 specs per region each)\n")
print(as.data.frame(summ), digits = 3)

cat("\n== By ROI side (median partial r / % sig)\n")
print(as.data.frame(res %>% group_by(region, side, stress_version) %>%
  summarise(med = round(median(partial_r), 3), sig = round(100 * mean(p < .05), 1),
            .groups = "drop") %>%
  mutate(cell = paste0(med, " / ", sig)) %>% select(-med, -sig) %>%
  pivot_wider(names_from = stress_version, values_from = cell)))

p <- ggplot(res %>% mutate(stress_version = factor(stress_version, levels = rev(alts),
                                                   labels = lab[rev(alts)])),
            aes(partial_r, stress_version)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(outlier.size = .4, fill = "grey90") +
  facet_wrap(~ region) +
  labs(x = "Partial r (stress, volume) across 288 specifications", y = NULL,
       title = "Handling the high-stress tail without dropping participants (N = 187)") +
  theme_bw(base_size = 11)
# LOCKED 2026-12-03 (Jamie: "Lock all eight"): the supplement version of this figure is drawn by 30_supplement_figs.R; disabled here so a re-run cannot overwrite it.
if (FALSE) ggsave(file.path(out_dir, "tail_alternatives.png"), p, width = 9, height = 5, dpi = 300)

# --- Leave-one-out on reference specifications -------------------------------
ref <- grid %>% filter(head == "eTIV_cov", cat12, race, parent_educ, puberty,
                       !clinical, transform == "raw")
loo <- ref %>% split(.$spec_id) %>% map_dfr(function(s) {
  full <- fit_spec(s, data_common)
  drops <- map_dfr(seq_len(nrow(data_common)), function(i) {
    r <- fit_spec(s, data_common[-i, ])
    tibble(dropped = data_common$src_subject_id[i],
           stress = data_common$stressth[i], partial_r = r$partial_r, p = r$p)
  })
  tibble(region = s$region, side = s$side, full_r = full$partial_r, full_p = full$p,
         loo_r_min = min(drops$partial_r), loo_r_max = max(drops$partial_r),
         loo_p_max = max(drops$p),
         n_single_drops_flip_sig = if (full$p < .05) sum(drops$p >= .05) else
                                   sum(drops$p < .05))
         # Public copy: the ID and stress score of the most influential participant are not written (NDA data use terms).
})
write.csv(loo, file.path(out_dir, "tail_leave_one_out.csv"), row.names = FALSE)
cat("\n== Leave-one-out, reference specs (eTIV cov + all covariates, raw stress)\n")
cat("   n_single_drops_flip_sig = how many single deletions flip the p < .05 verdict\n")
print(as.data.frame(loo), digits = 3)
