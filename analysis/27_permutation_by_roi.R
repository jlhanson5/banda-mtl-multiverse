# 27_permutation_by_roi.R — the whole-multiverse permutation test (02), broken down by ROI.
# Jamie, 2026-12-03, on the per-ROI spec curve: "how to show permutation info/values?"
# Same scheme, seed and B as 02: each permutation shuffles stress once and applies the
# shuffle to all 576 specs per region. Here the statistics are also kept per ROI
# (Left / Right / Total, 192 specs each), plus each ROI's ranked permuted curve for an
# envelope. Check: the region-level stats must reproduce permutation_null_stats.csv.
# Run from the project root.
source("analysis/00_data.R")
source("analysis/fns.R")
suppressPackageStartupMessages(library(parallel))
RNGkind("L'Ecuyer-CMRG"); set.seed(20261202)
B <- 2000; n_cores <- max(1, detectCores() - 1); out_dir <- "output"
prim_grid <- grid %>% filter(primary); n <- nrow(data_common)

pre <- prim_grid %>% split(.$spec_id) %>% map(function(s) {
  ps <- prep_spec(s, data_common); stopifnot(nrow(ps$d) == n)
  Z <- model.matrix(reformulate(ps$rhs), data = ps$d); qz <- qr(Z)
  list(spec_id = s$spec_id, region = s$region, side = s$side, qz = qz, x = ps$d$x_z,
       ry = qr.resid(qz, ps$d$y_z), df = n - ncol(Z) - 1)
})
fwl <- function(p, x) {
  rx <- qr.resid(p$qz, x); sxx <- sum(rx^2); b <- sum(rx * p$ry) / sxx
  se <- sqrt(sum((p$ry - b * rx)^2) / p$df / sxx); t <- b / se
  c(beta = b, t = t, p = 2 * pt(-abs(t), p$df), pr = t / sqrt(t^2 + p$df))
}
regions <- map_chr(pre, "region"); sides <- map_chr(pre, "side")
stats <- function(d, ...) d %>% group_by(...) %>% summarise(median_pr = median(partial_r),
  n_sig_neg = sum(p < .05 & beta < 0), n_specs = n(), .groups = "drop")

obs <- map_dfr(pre, function(p) { r <- fwl(p, p$x); tibble(region = p$region, side = p$side,
  beta = r[["beta"]], p = r[["p"]], partial_r = r[["pr"]]) })

# Same call structure as 02 so each permutation index gets the same RNG stream.
perm_one <- function(b) {
  idx <- sample.int(n)
  r <- vapply(pre, function(p) fwl(p, p$x[idx]), numeric(4))
  d <- tibble(region = regions, side = sides, beta = r["beta", ], p = r["p", ], partial_r = r["pr", ])
  list(reg = stats(d, region) %>% mutate(perm = b),
       roi = stats(d, region, side) %>% mutate(perm = b),
       curve = d %>% group_by(region, side) %>% arrange(partial_r, .by_group = TRUE) %>%
         mutate(rank = row_number()) %>% ungroup() %>% select(region, side, rank, partial_r))
}
res <- mclapply(seq_len(B), perm_one, mc.cores = n_cores, mc.set.seed = TRUE)
reg <- bind_rows(map(res, "reg")); roi <- bind_rows(map(res, "roi"))

# Check against 02's saved null
old <- read.csv(file.path(out_dir, "permutation_null_stats.csv"))
chk <- inner_join(reg, old, by = c("region", "perm"), suffix = c("", ".old"))
same <- nrow(chk) == nrow(old) && max(abs(chk$median_pr - chk$median_pr.old)) < 1e-12 &&
  all(chk$n_sig_neg == chk$n_sig_neg.old)
message("Region-level null reproduces 02 exactly: ", same)
stopifnot(same)

# Per-ROI test
o <- stats(obs, region, side)
roi_p <- o %>% left_join(roi, by = c("region", "side"), suffix = c("", ".null")) %>%
  group_by(region, side) %>% summarise(
    median_pr = first(median_pr), n_sig_neg = first(n_sig_neg), n_specs = first(n_specs),
    null_median_lo = quantile(median_pr.null, .025), null_median_hi = quantile(median_pr.null, .975),
    null_n_sig_95 = quantile(n_sig_neg.null, .95),
    p_median_pr = (1 + sum(median_pr.null <= median_pr)) / (1 + B),
    p_n_sig_neg = (1 + sum(n_sig_neg.null >= n_sig_neg)) / (1 + B), .groups = "drop")
env <- bind_rows(map(res, "curve")) %>% group_by(region, side, rank) %>%
  summarise(lo = quantile(partial_r, .025), mid = median(partial_r), hi = quantile(partial_r, .975), .groups = "drop")

write.csv(roi_p, file.path(out_dir, "permutation_by_roi_summary.csv"), row.names = FALSE)
write.csv(roi, file.path(out_dir, "permutation_by_roi_null.csv"), row.names = FALSE)
write.csv(env, file.path(out_dir, "permutation_by_roi_curve.csv"), row.names = FALSE)
print(as.data.frame(roi_p), digits = 3)
