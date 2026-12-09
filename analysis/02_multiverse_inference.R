# =============================================================================
# 02_multiverse_inference.R  —  Inference on the multiverse as a whole
# Run from the repository root:  Rscript analysis/02_multiverse_inference.R
#
# B1. Permutation test of the whole specification curve (Simonsohn, Simmons &
#     Nelson, 2020, Nature Human Behaviour). In each of 2,000 permutations the
#     stress vector is shuffled ONCE and that same shuffle is used in all 576
#     specifications, preserving the dependence among specifications. Test
#     statistics (per region):
#       - median partial r (headline effect size)
#       - number of specifications with p < .05 in the dominant (negative) sign
#       - number of specifications with a negative estimate
#     One-sided permutation p = (1 + #perm stats at least as extreme) / (1 + B).
#     Note: shuffling stress also breaks its association with covariates; this
#     is the standard approximation used in specification-curve inference.
#
# B2. Variance decomposition: share of between-specification variance in the
#     partial r explained by each decision node. The primary grid is
#     fully crossed and balanced, so the main-effect sums of squares are
#     orthogonal and sum (with the interaction residual) to the total.
#
# Primary multiverse only, common sample (N = 187).
# Fitting uses the Frisch-Waugh-Lovell theorem for speed: the outcome and the
# stress vector are residualized on each specification's covariate matrix,
# which gives the same estimate, SE and t as lm(). Checked against lm() below.
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

suppressPackageStartupMessages(library(parallel))
RNGkind("L'Ecuyer-CMRG"); set.seed(20261202)   # reproducible across cores
B       <- 2000
n_cores <- max(1, detectCores() - 1)
out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

prim_grid <- grid %>% filter(primary)
n  <- nrow(data_common)

# --- Precompute per-specification pieces (no NA in data_common) ---------------
pre <- prim_grid %>% split(.$spec_id) %>% map(function(s) {
  ps <- prep_spec(s, data_common)
  stopifnot(nrow(ps$d) == n)
  Z  <- model.matrix(reformulate(ps$rhs), data = ps$d)
  qz <- qr(Z)
  # x is this spec's z-scored stress (raw or log); rows are in the same order
  # in every spec, so one permutation index shuffles all specs identically
  list(spec_id = s$spec_id, region = s$region, qz = qz, x = ps$d$x_z,
       ry = qr.resid(qz, ps$d$y_z), df = n - ncol(Z) - 1)
})

fwl <- function(p, x) {
  rx  <- qr.resid(p$qz, x)
  sxx <- sum(rx^2)
  b   <- sum(rx * p$ry) / sxx
  se  <- sqrt(sum((p$ry - b * rx)^2) / p$df / sxx)
  t   <- b / se
  c(beta = b, t = t, p = 2 * pt(-abs(t), p$df), pr = t / sqrt(t^2 + p$df))
}

# --- Observed curve; check against lm() results from 01 ----------------------
stopifnot(all(map_lgl(pre, ~ identical(nrow(data_common), length(.x$x)))))
obs <- map_dfr(pre, function(p) { r <- fwl(p, p$x); tibble(spec_id = p$spec_id, beta = r[["beta"]], t = r[["t"]], p = r[["p"]], partial_r = r[["pr"]]) }) %>%
  left_join(prim_grid, by = "spec_id")
core <- read.csv(file.path(out_dir, "core_multiverse_results.csv")) %>%
  filter(sample == "common", primary)
chk  <- inner_join(obs, core, by = "spec_id", suffix = c("", ".lm"))
stopifnot(nrow(chk) == nrow(obs),
          max(abs(chk$beta - chk$beta.lm)) < 1e-10,
          max(abs(chk$t - chk$t.lm)) < 1e-8,
          max(abs(chk$partial_r - chk$partial_r.lm)) < 1e-10)
message("FWL fits match lm() for all ", nrow(chk), " specifications.")

curve_stats <- function(d) d %>% group_by(region) %>% summarise(
  median_pr   = median(partial_r),
  n_sig_neg   = sum(p < .05 & beta < 0),
  n_neg       = sum(beta < 0),
  n_specs     = n(), .groups = "drop")

obs_stats <- curve_stats(obs)

# --- Permutations -------------------------------------------------------------
regions <- map_chr(pre, "region")
perm_one <- function(b) {
  idx <- sample.int(n)
  r   <- vapply(pre, function(p) fwl(p, p$x[idx]), numeric(4))
  tibble(region = regions, beta = r["beta", ], p = r["p", ], partial_r = r["pr", ]) %>%
    curve_stats() %>% mutate(perm = b)
}
perm_stats <- bind_rows(mclapply(seq_len(B), perm_one, mc.cores = n_cores,
                                 mc.set.seed = TRUE))
write.csv(perm_stats, file.path(out_dir, "permutation_null_stats.csv"), row.names = FALSE)

perm_p <- obs_stats %>%
  left_join(perm_stats, by = "region", suffix = c("", ".null")) %>%
  group_by(region, median_pr, n_sig_neg, n_neg, n_specs) %>%
  summarise(
    null_median_pr_95 = paste(round(quantile(median_pr.null, c(.025, .975)), 3), collapse = " to "),
    p_median_pr = (1 + sum(median_pr.null <= median_pr)) / (1 + B),
    null_n_sig_neg_95 = quantile(n_sig_neg.null, .95),
    p_n_sig_neg   = (1 + sum(n_sig_neg.null >= n_sig_neg)) / (1 + B),
    null_n_neg_95 = quantile(n_neg.null, .95),
    p_n_neg       = (1 + sum(n_neg.null >= n_neg)) / (1 + B),
    .groups = "drop")

write.csv(perm_p, file.path(out_dir, "permutation_test_summary.csv"), row.names = FALSE)
cat("\n== Permutation test (B =", B, ")\n"); print(as.data.frame(perm_p), digits = 3)

# Null-distribution figure
pl <- perm_stats %>%
  select(region, `Median partial r` = median_pr,
         `Specifications p < .05 (negative)` = n_sig_neg) %>%
  pivot_longer(-region, names_to = "stat") %>%
  ggplot(aes(value)) +
  geom_histogram(bins = 40, fill = "grey70", colour = "white") +
  geom_vline(data = obs_stats %>%
               select(region, `Median partial r` = median_pr,
                      `Specifications p < .05 (negative)` = n_sig_neg) %>%
               pivot_longer(-region, names_to = "stat"),
             aes(xintercept = value), colour = "#D7263D", linewidth = 1) +
  facet_grid(region ~ stat, scales = "free") +
  labs(x = NULL, y = "Permutations",
       title = paste0("Observed (red) vs. permutation null (", B, " shuffles of stress)")) +
  theme_bw(base_size = 11)
ggsave(file.path(out_dir, "permutation_null.png"), pl, width = 9, height = 6, dpi = 300)

# --- B2: variance decomposition -----------------------------------------------
vd <- obs %>% group_by(region) %>% group_modify(function(d, k) {
  a  <- anova(lm(partial_r ~ side + head + cat12 + race + parent_educ +
                   clinical + transform, data = d))
  ss <- setNames(a$`Sum Sq`, rownames(a))
  tibble(node = recode(names(ss), side = "ROI (left/right/total)",
                       head = "Head-size method", cat12 = "CAT12",
                       race = "Race", parent_educ = "Parental education",
                       puberty = "Puberty", clinical = "Diagnostic group",
                       transform = "Stress transform", Residuals = "Interactions"),
         pct_variance = 100 * ss / sum(ss))
}) %>% ungroup()
write.csv(vd, file.path(out_dir, "variance_decomposition.csv"), row.names = FALSE)
cat("\n== Variance in partial r explained by each decision node (%)\n")
print(as.data.frame(vd %>% pivot_wider(names_from = region, values_from = pct_variance)), digits = 3)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_inference.txt"))
