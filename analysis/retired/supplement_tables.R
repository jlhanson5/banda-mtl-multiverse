# =============================================================================
# retired/supplement_tables.R  —  Assemble revised supplementary tables
# Run from the project root after 01-05, 07-17, 19-20 and
# checks/headsize_method_comparison.R.
# Writes supplement/supplement_revised.md (+ .docx via pandoc)
# and copies the per-specification results as CSV.
# Table numbers are provisional (S-A, S-B, ...); final numbering happens when
# the manuscript is rewritten.
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(knitr) })

o   <- "output"
sup <- "supplement"
dir.create(sup, showWarnings = FALSE)
# LOCKED 2026-12-03 (Jamie: "Lock all eight"): supplement_revised.md is now hand-edited and its figures are locked
# (LOCKED_figures.csv). This script would rewrite the .md from scratch and copy archived figures back, so it stops here.
if (file.exists(file.path(sup, "LOCKED_figures.csv")))
  stop("Supplement is locked (", file.path(sup, "LOCKED_figures.csv"), "): edit supplement_revised.md directly and rebuild the docx with pandoc.")
rd  <- function(f) read.csv(file.path(o, f))
r3  <- function(d) mutate(d, across(where(is.numeric), ~ round(.x, 3)))
out <- character()
add <- function(title, note, d) {
  out <<- c(out, paste0("## ", title), "", note, "",
            kable(r3(d), format = "pipe"), "", "")
}
lab_tr <- c(raw = "Raw", log = "log(x + 1)", winsor95 = "Winsorized 95th")  # log kept for 05

core <- rd("core_multiverse_results.csv")
N    <- max(core$n[core$sample == "common"])

add("Table S-A. Revised multiverse: summary by region",
    paste0("Volume regressed on stress. Partial r = headline effect size. Common sample N = ", N,
           "; available-case = each model uses all participants with complete data on its variables. ",
           "Specifications: 3 ROI x 6 head-size x 8 covariate sets x 2 diagnostic-group x 2 stress-transform (raw, winsorized 95th) = 576 per region. Age, sex and puberty are in every model (Table S-O drops puberty)."),
    rd("core_summary_by_region.csv") %>%
      select(sample, region, n_specs, median_pr, min_pr, max_pr, pct_neg, pct_sig, n_range))

add("Table S-B. Revised multiverse: summary by level of each decision node (common sample)",
    "Each row pools all specifications sharing that level.",
    rd("core_summary_by_fork.csv") %>%
      select(fork, region, level, n_specs, median_pr, min_pr, max_pr, pct_sig))

add("Table S-C. Whole-multiverse permutation test",
    "2,000 permutations of stress; each permutation applies the same shuffle to every specification (Simonsohn et al., 2020). One-sided p = (1 + # null >= observed) / (1 + B). The share-negative statistic is reported for completeness but has little power because specifications move together.",
    rd("permutation_test_summary.csv"))

add("Table S-D. Variance in partial r explained by each decision node (%)",
    "Sequential sums of squares from a main-effects model of partial r; the design is fully crossed and balanced, so main effects are orthogonal. 'Interactions' = residual.",
    rd("variance_decomposition.csv") %>% pivot_wider(names_from = region, values_from = pct_variance))

add("Table S-D2. Head-size fork: variance between vs within families (%)",
    "Families: none / intracranial (none, eTIV covariate, residual, proportion) vs brain tissue (BrainSegVol, TotalGrayVol covariates). Shares of the head-size fork's own variance in partial r.",
    rd("headsize_family_split.csv"))

lat <- rd("laterality_tests.csv")
add("Table S-E. Hemisphere differences in the stress association (beta left - beta right)",
    "Difference-score models: z(adjusted left) - z(adjusted right) regressed on z(stress) + covariates; equivalent to a hemisphere x stress interaction with hemisphere-specific covariate effects.",
    lat %>% group_by(region, clinical, transform) %>% summarise(
      n_specs = n(), median_beta_L = median(beta_left), median_beta_R = median(beta_right),
      median_diff = median(diff_beta), min_p = min(p), pct_p_lt_05 = 100 * mean(p < .05),
      .groups = "drop") %>% mutate(transform = lab_tr[transform]))

add("Table S-F. Head-size adjustment: residual method vs covariate, same measure",
    "Residual = volume residualized on the head-size measure before analysis; covariate = head-size measure entered in the model. Proportion = volume / eTIV.",
    rd("headsize_method_comparison.csv") %>% group_by(region, measure, approach) %>%
      summarise(n_specs = n(), median_pr = median(partial_r), pct_sig = 100 * mean(p < .05),
                .groups = "drop"))

add("Table S-G. Handling the high-stress tail without excluding participants",
    paste0("All N = ", N, "; 288 specifications per region per row (raw-stress multiverse cells). Top 20% vs rest is exploratory: its cutpoint was chosen after inspecting stress-quintile means."),
    rd("tail_alternatives_summary.csv"))

add("Table S-H. Robust (MM) regression vs OLS across the multiverse",
    "robustbase::lmrob, setting KS2014. Non-converged fits excluded.",
    rd("influence_robust_regression.csv") %>% filter(converged) %>%
      group_by(region, transform) %>% summarise(
        n_specs = n(), ols_median_pr = median(partial_r), robust_median_pr = median(rob_pr),
        ols_pct_sig = 100 * mean(p < .05), robust_pct_sig = 100 * mean(rob_p < .05),
        .groups = "drop") %>% mutate(transform = lab_tr[transform]))

add("Table S-I. Influential observations (Cook's D > 4/n), reference specifications",
    "Reference specification: eTIV covariate + age, sex, CAT12, race, parental education, puberty; raw stress; no diagnostic group.",
    rd("influence_cooks.csv") %>% select(region, side, n_influential, n_infl_top10_stress,
                                         pr_all, p_all, pr_drop_infl, p_drop_infl))

add("Table S-J. Excluding the highest-stress participants (sensitivity)",
    "Shown for completeness; exclusion reduces both N and the range of stress. Table S-G gives alternatives that retain all participants.",
    rd("influence_trimming.csv") %>% mutate(transform = lab_tr[transform]))

add("Table S-K. Leave-one-out stability, reference specifications",
    "Each participant removed in turn. n_flip = number of single removals that change the p < .05 verdict.",
    rd("tail_leave_one_out.csv") %>% select(region, side, full_r, full_p, loo_r_min,
                                            loo_r_max, loo_p_max,
                                            n_flip = n_single_drops_flip_sig))

add("Table S-L. Test of non-linearity (natural spline, 3 df, vs linear), reference specifications",
    "", rd("influence_shape.csv"))

if (file.exists(file.path(o, "race_coding_summary.csv")))
  add("Table S-M. Coding of race in race-adjusted specifications",
      "288 race-including specifications per region. binary = White vs non-White (Unknown treated as missing, so 7 fewer participants); three = White / non-White / Unknown or not reported (multiverse coding); detailed = White / More than one race / Black / Asian / Unknown. The known_race rows compare all codings on identical participants. max_abs_diff and n_sig_verdict_differs are relative to the three-group coding.",
      rd("race_coding_summary.csv"))

if (file.exists(file.path(o, "parent_educ_coding_summary.csv")))
  add("Table S-N. Coding of parental education in education-adjusted specifications",
      "288 education-including specifications per region, same participants for both. three = <=HS/Vocational / Some college / 4-year or higher, the multiverse coding; binary = 4-year or higher vs less. Results without parental education are the 'out' level of the main multiverse (Table S-B).",
      rd("parent_educ_coding_summary.csv"))

if (file.exists(file.path(o, "puberty_sensitivity_summary.csv")))
  add("Table S-O. Primary multiverse with and without puberty adjustment",
      "Every primary specification (576 per region) refit without puberty on the same participants. Puberty is adjusted in all primary models because pubertal stage relates to subcortical development; it is dropped here because stress may also advance pubertal timing, making puberty a possible mediator.",
      rd("puberty_sensitivity_summary.csv"))

if (file.exists(file.path(o, "imputed_covariates_summary.csv")))
  add("Table S-P. Complete-case vs multiply imputed covariates",
      "Imputed: everyone with stress, volumes, age and sex (N = 197); race, parental education and puberty imputed with mice (m = 20; polytomous regression / predictive mean matching; imputation model includes stress and hemispheric volumes). Estimates pooled by Rubin's rules (Barnard-Rubin df); partial r pooled on the Fisher-z scale. Complete case = primary multiverse sample. max_fmi = largest fraction of missing information for the stress coefficient.",
      rd("imputed_covariates_summary.csv"))

if (file.exists(file.path(o, "symptom_severity_summary.csv")))
  add("Table S-Q. Clinical adjustment: diagnostic group vs continuous internalizing symptoms",
      "Each level crossed with all other primary forks (288 specifications per level per region). none = no clinical covariate; group = Control / Anxiety / Depression; cbcl_int = CBCL internalizing raw score (parent report, T1). All levels fitted on the same participants (complete-case sample with the CBCL score). Parent report is used because youth-reported severity correlates .71-.78 with youth-reported stress.",
      rd("symptom_severity_summary.csv"))

if (file.exists(file.path(o, "residual_diagnostics_summary.csv")))
  add("Table S-R. Residual diagnostics across the primary multiverse",
      "Shapiro-Wilk test of OLS residuals; residual skewness and excess kurtosis (medians); Koenker-Breusch-Pagan test of heteroskedasticity; % of specifications with stress p < .05 using OLS vs HC3 heteroskedasticity-consistent standard errors. OLS assumes nothing about the distribution of stress itself.",
      rd("residual_diagnostics_summary.csv"))

if (file.exists(file.path(o, "strain_correlations.csv"))) {
  add("Table S-S. STRAIN scores: descriptives",
      "Common sample. Severity scores weight each stressor by rated severity; total = acute life events + chronic difficulties.",
      rd("strain_descriptives.csv") %>% select(-score))
  add("Table S-T. STRAIN scores: intercorrelations",
      "Lower triangle: Pearson r; upper triangle: Spearman rho. The six scores are nested, so the secondary analysis (Table S-U) tests scoring choices, not independent constructs.",
      rd("strain_correlations.csv") %>% rename(` ` = X))
  add("Table S-U. Secondary analysis: each STRAIN score in the full primary multiverse",
      "Each score replaces total severity (the primary-analysis anchor) in all 576 specifications per region (192 per ROI), same participants and model.",
      rd("strain_secondary_summary.csv"))
}

if (file.exists(file.path(o, "handedness_summary.csv"))) {
  add("Table S-V. Handedness: primary multiverse with and without adjustment",
      "Chapman Handedness Inventory (youth report, T1; 13 items). Laterality index LI = (right - left) / (right + left) across items. Item coding 2 = right, 0 = left, 1 = either inferred from response distributions. 'right/mixed writers only' excludes participants who write with the left hand. Handedness was unrelated to stress (r = -.01), and in the reference specification the stress slope did not differ between left and right writers (interaction p = .98).",
      rd("handedness_summary.csv"))
  add("Table S-W. Handedness: hemisphere-difference tests with and without adjustment",
      "Difference-score tests as in Table S-E, 192 specifications per region.",
      rd("handedness_laterality.csv"))
}

if (file.exists(file.path(o, "iq_summary.csv")))
  add("Table S-X. Adjusting for IQ",
      "WASI-II two-subtest full scale (youth, T1), entered as the sum of age-normed Vocabulary and Matrix Reasoning T-scores (the FSIQ-2 composite is not in the release). Every primary specification fitted with and without IQ on the same participants. IQ correlated r = -.16 with stress, .16 with total amygdala and .18 with total hippocampal volume.",
      rd("iq_summary.csv"))

if (file.exists(file.path(o, "sex_moderation_summary.csv")))
  add("Table S-Y. Sex as a moderator of the stress-volume association",
      "Interaction model: volume ~ stress x sex + covariates, every primary specification; beta = standardized stress slope for girls (reference) and boys (girls + interaction). Stratified partial r = the same specification fitted within each sex without the sex covariate. Girls n = 119, boys n = 68; girls reported more stress (mean 58 vs 38) and made up 80% of the depression group. The interaction test has limited power; interpret slopes, not significance counts.",
      rd("sex_moderation_summary.csv"))

if (file.exists(file.path(o, "strain_expanded_summary.csv"))) {
  add("Table S-Z1. Expanded STRAIN analysis: scores used",
      "Count and severity scores for the core summary, 10 life domains and 5 social-psychological characteristics. Work and reproduction domains omitted (4% and 0.5% of participants exposed). pct_nonzero = % of participants with any exposure; r_total_severity = correlation with the primary stress measure.",
      rd("strain_expanded_measures.csv") %>% select(-var))
  add("Table S-Z2. Expanded STRAIN analysis: summary by score family",
      "Each score x ROI (left / right / total) fitted with fixed covariates: age, sex, puberty, eTIV. Raw scores. Benjamini-Hochberg FDR across the 108 models per region. Exploratory: the scores overlap heavily, so this maps where the association sits rather than providing independent tests. n_maxT_lt_05 = models with permutation max-T adjusted p < .05 (Table S-Z3). Full results: strain_expanded_results.csv.",
      rd("strain_expanded_summary.csv"))
  add("Table S-Z3. Expanded STRAIN analysis: permutation tests",
      "B = 2,000. Each permutation shuffles participants' rows of all 36 scores together (keeping their correlations) and refits all 108 models per region, as in the primary permutation test. One-sided p = (1 + # null at least as extreme) / (1 + B). n_sig_neg = models with a negative estimate and p < .05; n_fdr = models with BH q < .05. max_abs_t_crit_95 = 95th percentile of the largest |t| across the 108 models; models above it have max-T (familywise) adjusted p < .05.",
      rd("strain_expanded_permutation.csv"))
  add("Table S-Z4. Expanded STRAIN analysis: models surviving max-T correction",
      "Single-step max-T adjusted p (Westfall & Young, 1993) from the permutations in Table S-Z3; controls the familywise error rate across the 108 models per region.",
      rd("strain_expanded_results.csv") %>% filter(p_maxT < .05) %>% arrange(region, p_maxT) %>%
        select(region, score = label, metric, side, partial_r, p, p_fdr, p_maxT))
}

if (file.exists(file.path(o, "housing_check_summary.csv"))) {
  add("Table S-Z5. Housing-domain stress by diagnostic group",
      "STRAIN housing domain, common sample (N = 187). pct_any_housing = % reporting any housing stressor.",
      rd("housing_descriptives.csv"))
  add("Table S-Z6. What drives the housing association?",
      "Partial r between STRAIN housing count or severity and each ROI (* p < .05). Base covariates: age, sex, puberty, eTIV; rows add to or change the base model. 'Other STRAIN stress' = total severity minus housing severity. 'Exposed only' = participants with any housing stressor. Full results: housing_check_results.csv.",
      rd("housing_check_summary.csv"))
}

figs <- c("flow_diagram.png", "core_speccurve_amygdala.png", "core_speccurve_hippocampus.png",
          "permutation_null.png", "laterality_differences.png",
          "influence_shape.png", "tail_alternatives.png",
          "residual_diagnostics.png", "strain_secondary.png",
          "strain_expanded.png", "strain_expanded_permutation.png",
          "strain_expanded_curve.png", "strain_expanded_heatmap.png", "housing_check.png")
# Retired 2026-12-04 (Jamie: "OK, looks good. Lock things in"): supplement figures are locked in
# supplement/LOCKED_figures.csv, each with one owner script; this copy would overwrite them.
if (FALSE) file.copy(file.path(o, figs), file.path(sup, figs), overwrite = TRUE)
out <- c(out, "## Supplementary figures", "",
         paste0("![", figs, "](", figs, ")\n"))

write.csv(core %>% filter(sample == "common"),
          file.path(sup, "TableS_full_multiverse_common_sample.csv"), row.names = FALSE)
write.csv(core %>% filter(sample == "available"),
          file.path(sup, "TableS_full_multiverse_available_case.csv"), row.names = FALSE)

# Retired 2026-12-04 (Jamie: "Lock things in"): supplement_revised.md is now hand-edited (captions S1-S15,
# reviewer text); regenerating it here would erase that. The table CSVs above are still written.
if (FALSE) {
md <- file.path(sup, "supplement_revised.md")
writeLines(c("# Supplementary Material (revised analyses) — IMAG-26-0806", "",
             paste("Generated", Sys.Date(), "by analysis/retired/supplement_tables.R"), "",
             out), md)
if (nzchar(Sys.which("pandoc"))) {
  owd <- setwd(sup)
  system2("pandoc", c("supplement_revised.md", "-o", "supplement_revised.docx"))
  setwd(owd)
}
message("Wrote ", md)
}
