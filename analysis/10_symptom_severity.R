# =============================================================================
# 10_symptom_severity.R  —  Supplementary check: clinical adjustment as a
# three-level fork. Run from the project root. Jamie, 2026-12-02: diagnostic
# group stays an in/out fork in the main multiverse; this supplement adds
# continuous, parent-reported symptom severity as alternatives (R1.8, R2.7, R3.2).
#
# Levels (each crossed with the other primary forks, 288 specs per level per
# region). Trimmed to none / group / CBCL internalizing (Jamie, 2026-12-02:
# "just leave internalizing"):
#   none        : no clinical covariate
#   group       : diagnostic group (Control / Anxiety / Depression)
#   cbcl_int    : CBCL internalizing raw score, parent report, T1
# Parent report is used because youth-report severity (RCADS, MFQ-child)
# correlates .71-.78 with youth-reported STRAIN stress (shared reporter).
# All levels are fitted on the same participants (common sample with the
# CBCL internalizing score).
# =============================================================================

source("analysis/00_data.R")
source("analysis/helpers/fns.R")
source("analysis/helpers/paths.R")
F <- "data/nda_raw/"

get_t1 <- function(file, var, resp = NULL) {
  x <- read.delim(paste0(F, file), stringsAsFactors = FALSE)[-1, ]
  if (!is.null(resp)) x <- x[x$respondent == resp, ]
  x <- x[x$visit == "T1", c("src_subject_id", var)]
  x[[var]] <- suppressWarnings(as.numeric(x[[var]]))
  x[[var]][x[[var]] >= 999] <- NA
  x[!duplicated(x$src_subject_id), ]
}
sev <- get_t1("cbcl01.txt", "cbcl_internal_raw") %>%
  rename(cbcl_int = cbcl_internal_raw)

d <- data_common %>% left_join(sev, by = "src_subject_id") %>%
  filter(!is.na(cbcl_int))
cat("Common sample:", nrow(data_common), " with CBCL internalizing:", nrow(d), "\n")
print(round(cor(d[, c("stressth", "cbcl_int")]), 2))

# Clinical covariate chosen by s$adj
base_spec_covs <- spec_covs
adj_covs <- list(none = NULL, group = NULL, cbcl_int = "cbcl_int")
spec_covs <- function(s) c(base_spec_covs(s), adj_covs[[s$adj]])

levels_adj <- names(adj_covs)
specs <- grid %>% filter(primary, !clinical) %>% select(-spec_id) %>%
  crossing(adj = levels_adj) %>%
  mutate(clinical = adj == "group", spec_id = row_number())

res <- specs %>% split(.$spec_id) %>%
  map_dfr(function(s) fit_spec(s, d)) %>%
  left_join(specs, by = "spec_id") %>%
  mutate(adj = factor(adj, levels_adj))
write.csv(res %>% select(-formula), out_path("symptom_severity_results.csv"),
          row.names = FALSE)

summ <- res %>% mutate(side = factor(side, c("Left", "Right", "Total"))) %>%
  group_by(region, side, adj) %>%
  summarise(n = max(n), n_specs = n(), median_pr = median(partial_r),
            min_pr = min(partial_r), max_pr = max(partial_r),
            pct_sig = 100 * mean(p < .05), .groups = "drop")
summ_region <- res %>% group_by(region, adj) %>%
  summarise(n = max(n), n_specs = n(), median_pr = median(partial_r),
            min_pr = min(partial_r), max_pr = max(partial_r),
            pct_sig = 100 * mean(p < .05), .groups = "drop") %>%
  mutate(side = "All")
out <- bind_rows(summ_region, summ %>% mutate(side = as.character(side))) %>%
  select(region, side, adj, everything())
write.csv(out, out_path("symptom_severity_summary.csv"), row.names = FALSE)
print(as.data.frame(out), digits = 3)
