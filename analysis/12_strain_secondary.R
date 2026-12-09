# =============================================================================
# 12_strain_secondary.R  —  Secondary analysis: stress operationalization
# Run from the project root. Revised version of the submission's secondary
# multiverse (R1.2, R2.8, E1, E2).
#
# Each of the six STRAIN scores replaces total severity in the full primary
# multiverse (576 specifications per region), on the same participants and
# with the same model (volume ~ stress + covariates, partial r). Total
# severity (stressth) is the primary-analysis anchor, labelled as such.
#
# The six scores are nested, not independent: total = acute + chronic, and
# severity is weighted count. Their correlation matrix is written alongside,
# so the secondary analysis reads as a check on scoring, not as six tests.
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
out_dir <- "output"
suppressPackageStartupMessages(library(ggplot2))

lab <- c(stressth = "Total severity (primary)", stressct = "Total count",
         evntth = "Acute severity", evntct = "Acute count",
         diffth = "Chronic severity", diffct = "Chronic count")
d <- data_common
stopifnot(all(complete.cases(d[, strain_vars])))

# --- Correlations and descriptives ---------------------------------------------
skew <- function(x) mean((x - mean(x))^3) / sd(x)^3
desc <- tibble(score = names(lab), label = unname(lab)) %>%
  mutate(mean = map_dbl(score, ~ mean(d[[.x]])), sd = map_dbl(score, ~ sd(d[[.x]])),
         min = map_dbl(score, ~ min(d[[.x]])), max = map_dbl(score, ~ max(d[[.x]])),
         skew = map_dbl(score, ~ skew(d[[.x]])))
cm <- cor(d[, names(lab)])
cs <- cor(d[, names(lab)], method = "spearman")
cmat <- cm; cmat[upper.tri(cmat)] <- cs[upper.tri(cs)]   # lower = Pearson, upper = Spearman
dimnames(cmat) <- list(unname(lab), unname(lab))
write.csv(desc, file.path(out_dir, "strain_descriptives.csv"), row.names = FALSE)
write.csv(round(cmat, 2), file.path(out_dir, "strain_correlations.csv"))
print(desc, n = Inf); print(round(cmat, 2))

# --- Multiverse for each score ---------------------------------------------------
specs <- grid %>% filter(primary)
res <- map_dfr(names(lab), function(v) specs %>% split(.$spec_id) %>%
  map_dfr(function(s) fit_spec(s, d, stress_var = v)) %>%
  left_join(specs, by = "spec_id") %>% mutate(score = v))
write.csv(res %>% select(-formula), file.path(out_dir, "strain_secondary_results.csv"),
          row.names = FALSE)

sumf <- function(x) summarise(x, n = max(n), n_specs = n(), median_pr = median(partial_r),
                              min_pr = min(partial_r), max_pr = max(partial_r),
                              pct_sig = 100 * mean(p < .05), .groups = "drop")
summ <- bind_rows(
  res %>% group_by(region, score) %>% sumf() %>% mutate(side = "All"),
  res %>% group_by(region, side, score) %>% sumf()) %>%
  mutate(label = lab[score], side = factor(side, c("All", "Left", "Right", "Total")),
         score = factor(score, names(lab))) %>%
  arrange(region, side, score) %>% select(region, side, label, everything(), -score)
write.csv(summ, file.path(out_dir, "strain_secondary_summary.csv"), row.names = FALSE)
print(as.data.frame(summ %>% filter(side == "All")), digits = 3)

# --- Figure: distribution of partial r per score, by ROI -------------------------
pl <- res %>% mutate(label = factor(lab[score], rev(unname(lab))),
                     side = factor(side, c("Left", "Right", "Total"))) %>%
  ggplot(aes(partial_r, label)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_boxplot(outlier.size = .5, width = .6) +
  facet_grid(region ~ side) +
  labs(x = "Partial r (stress, volume) across 192 specifications per ROI", y = NULL,
       title = paste0("Secondary analysis: alternative STRAIN scores (N = ", nrow(d), ")")) +
  theme_bw(base_size = 10)
ggsave(file.path(out_dir, "strain_secondary.png"), pl, width = 9, height = 5.5, dpi = 300)
