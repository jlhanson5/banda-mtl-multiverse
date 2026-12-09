# =============================================================================
# 14_handedness.R  —  Candidate fork: handedness (R1.6, R2.1 laterality)
# Run from the project root after 01 and 03.
#
# Chapman Handedness Inventory (chaphand01, T1, youth report), 13 scored items
# (hu003 is empty in the release). Items are coded 0 / 1 / 2 in the NDA file;
# 2 is read as right, 0 as left, 1 as either hand (2 = 88% for writing, 0 =
# 10.5%, consistent with population rates). This coding is inferred from the
# distribution and should be confirmed against the NDA data dictionary.
#
# Laterality index (LI) = (# right - # left) / (# right + # left), range -1
# (fully left) to +1 (fully right), over answered items. Left-handed = writes
# with the left hand (hu002 = 0).
#
# Analyses (same participants throughout: common sample with handedness):
#   A. Every primary specification with vs without LI as a covariate
#   B. Hemisphere-difference tests (as in 03) with vs without LI
#   C. Primary specifications excluding left-handed writers
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
out_dir <- "output"

ch <- read.delim("data/nda_raw/chaphand01.txt", stringsAsFactors = FALSE)[-1, ] %>%
  filter(visit == "T1") %>% distinct(src_subject_id, .keep_all = TRUE)
items <- c("hu001", "hu002", paste0("hu0", sprintf("%02d", 4:14)))
ch[items] <- lapply(ch[items], function(x) suppressWarnings(as.numeric(x)))
ch <- ch %>% mutate(
  n_right = rowSums(across(all_of(items), ~ .x == 2), na.rm = TRUE),
  n_left  = rowSums(across(all_of(items), ~ .x == 0), na.rm = TRUE),
  hand_li = ifelse(n_right + n_left > 0, (n_right - n_left) / (n_right + n_left), 0),
  left_writer = hu002 == 0) %>%
  select(src_subject_id, hand_li, left_writer)

d <- data_common %>% left_join(ch, by = "src_subject_id") %>% filter(!is.na(hand_li))
cat("Common sample:", nrow(data_common), " with handedness:", nrow(d),
    " left writers:", sum(d$left_writer, na.rm = TRUE), "\n")
cat("LI: median", median(d$hand_li), " r(LI, stress) =", round(cor(d$hand_li, d$stressth), 3), "\n")
desc <- tibble(n = nrow(d), n_left_writers = sum(d$left_writer, na.rm = TRUE),
               median_li = median(d$hand_li), pct_li_lt_0 = 100 * mean(d$hand_li < 0),
               r_li_stress = cor(d$hand_li, d$stressth))

base_spec_covs <- spec_covs
with_hand <- function(on) {
  spec_covs <<- if (on) function(s) c(base_spec_covs(s), "hand_li") else base_spec_covs
}
specs <- grid %>% filter(primary)
fit_all <- function(df, label) specs %>% split(.$spec_id) %>%
  map_dfr(function(s) fit_spec(s, df)) %>% left_join(specs, by = "spec_id") %>%
  mutate(analysis = label)

# --- A and C --------------------------------------------------------------------
with_hand(FALSE); a0 <- fit_all(d, "without handedness")
with_hand(TRUE);  a1 <- fit_all(d, "with handedness (LI)")
with_hand(FALSE); a2 <- fit_all(d %>% filter(!left_writer), "right/mixed writers only")
res <- bind_rows(a0, a1, a2)
write.csv(res %>% select(-formula), file.path(out_dir, "handedness_results.csv"), row.names = FALSE)

summ <- res %>% mutate(side = factor(side, c("Left", "Right", "Total")),
                       analysis = factor(analysis, unique(analysis))) %>%
  group_by(region, side, analysis) %>%
  summarise(n = max(n), n_specs = n(), median_pr = median(partial_r),
            pct_sig = 100 * mean(p < .05), .groups = "drop")
write.csv(summ, file.path(out_dir, "handedness_summary.csv"), row.names = FALSE)
print(as.data.frame(summ), digits = 3)

# --- B: hemisphere differences ---------------------------------------------------
lat_grid <- grid %>% filter(primary, side == "Left") %>%
  mutate(right_roi = sub("Left", "Right", roi))
lat_fit <- function(label) lat_grid %>% split(.$spec_id) %>% map_dfr(function(s) {
  L <- prep_spec(s, d); R <- prep_spec(s, d, roi = s$right_roi)
  dd <- L$d; dd$diff <- L$d$y_z - R$d$y_z
  tt <- tidy(lm(reformulate(c("x_z", L$rhs), response = "diff"), data = dd)) %>%
    filter(term == "x_z")
  tibble(region = s$region, clinical = s$clinical, diff_beta = tt$estimate, p = tt$p.value)
}) %>% mutate(analysis = label)
with_hand(FALSE); l0 <- lat_fit("without handedness")
with_hand(TRUE);  l1 <- lat_fit("with handedness (LI)")
with_hand(FALSE)
lat <- bind_rows(l0, l1) %>% group_by(region, analysis) %>%
  summarise(n_specs = n(), median_diff = median(diff_beta), min_p = min(p),
            pct_p_lt_05 = 100 * mean(p < .05),
            pct_p_lt_05_with_group = 100 * mean(p[clinical] < .05), .groups = "drop")
write.csv(lat, file.path(out_dir, "handedness_laterality.csv"), row.names = FALSE)
write.csv(desc, file.path(out_dir, "handedness_descriptives.csv"), row.names = FALSE)
print(as.data.frame(lat), digits = 3)
