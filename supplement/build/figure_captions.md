# Supplementary figure captions, provisional numbering (source for tools/build_supplement.py, which renumbers them to the final order)

## Supplementary figures

**Figure S1. Participant flow.** From enrolment in BANDA (N = 215) to the analytic sample with complete data on all variables (N = 187). Dashed boxes: the two missing-data sensitivity samples.

![flow_diagram.png](flow_diagram.png)

**Figure S2. Intercorrelations of the six STRAIN lifetime scores.** Lower left (blue): Pearson correlations of the raw scores. Upper right (brown): Spearman rank correlations, which are not driven by the few very high scores. The two triangles are drawn apart because they report different coefficients; the diagonal names each score. Events = acute stressors; difficulties = chronic. All correlations lie between .71 and .98, so the six scores carry largely overlapping information. N = 187.

![strain_intercorrelations.png](strain_intercorrelations.png)

**Figure S3. Share of specifications with p < .05 for each head-size option.** For each region of interest and head-size option, the percentage of its 32 primary specifications (CAT12, race, parental education, diagnostic group, stress scaling) with p < .05. The no-adjustment specifications are not the strongest: their median partial r is weaker than the median across all options in every region of interest. The highest rates come from adjusting for brain volume or grey matter, two measures that contain the regions of interest themselves. Among the conventional options (no adjustment, eTIV covariate, proportion, residual), left amygdala is p < .05 in 75–100% of specifications, while the proportion method gives no p < .05 result outside the left amygdala. N = 187.

![headsize_pct_sig.png](headsize_pct_sig.png)

**Figure S4. Change in the stress–volume association when CAT12 image quality is added as a covariate.** For each of the 576 pairs of primary specifications that are identical except for CAT12 image quality (288 per region), the partial r with CAT12 minus the partial r without it. The largest change is .0077; the two sets of estimates correlate at .998, and 10 of the 576 pairs fall on different sides of p = .05. Adding CAT12 moves amygdala estimates very slightly toward zero and hippocampal estimates very slightly away from it. The CAT12 choice therefore adds little independent variation, and the effective multiverse is smaller than its nominal size. N = 187.

![cat12_change.png](cat12_change.png)

**Figure S5. Hemisphere differences in the stress association.** For each of the 192 head-size × covariate specifications per region, the difference between the left and right stress coefficients (left minus right volume regressed on stress, with the same covariates), with 95% CI. Full colour = left and right differ at p < .05; pale = p ≥ .05 (red = amygdala, orange = hippocampus). Negative values = stronger association on the left. N = 187.

![laterality_differences.png](laterality_differences.png)

**Figure S6. Handling the high-stress tail without dropping participants.** For each ROI, the share of its 96 specifications (head size × covariates × diagnostic group) with p < .05 under eight ways of scaling stress, all at N = 187. Shaded column = raw stress (the reference). Lines: solid = left, dashed = right, dot-dash = total; red = amygdala, orange = hippocampus. Effect sizes for every method are in Table S-G.

![tail_alternatives.png](tail_alternatives.png)

**Figure S7. Shape and influence in the reference specification.** Covariate-adjusted volume (eTIV covariate + age, sex, puberty, CAT12 quality, race, parental education) against raw STRAIN total stress severity for each region of interest. Coloured line = linear fit; dashed = loess; large points = stress-quintile means (±1 SE). Each panel reports the linear partial r, the robust (MM-estimation) partial r, the partial r after dropping participants with Cook's distance > 4/n, and the test of a natural spline (3 df) against the linear fit. N = 187.

![influence_shape.png](influence_shape.png)

**Figure S8. Distribution of lifetime stress severity, raw and winsorized, by diagnostic group.** STRAIN Total Lifetime Stressor Severity in the analytic sample, stacked by diagnostic group (Control n = 59, median 15; Anxiety n = 69, median 52; Depression n = 59, median 70). Left: raw scores, as used in the primary analyses (skewness 0.91). Right: scores winsorized at the 95th percentile (113), the alternative stress scaling in the multiverse; 10 participants above the cut-off are set to 113. Groups differ in stress severity (Kruskal-Wallis p < .001). N = 187.

![stress_distribution.png](stress_distribution.png)

**Figure S9. The stress–volume association within each diagnostic group.** Volume for each region of interest adjusted for age, sex, puberty, CAT12 image quality, race, parental education and eTIV (not for stress or diagnostic group), against raw STRAIN total stress severity. Coloured lines = least-squares fit within each group (Control n = 59, Anxiety n = 69, Depression n = 59); dashed = fit across everyone. The stress effect did not differ by group in any region of interest (stress × group, 2 df F test in the reference specification: p = .155 to .831). Within-group partial r was negative in the control (−.10 to −.26) and depression (−.12 to −.32) groups for every region of interest and near zero in the anxiety group (−.10 to .11); with 59–69 participants per group, these within-group estimates are imprecise. N = 187.

![group_within_between.png](group_within_between.png)

**Figure S10. Decision nodes of the primary multiverse.** Each column is one analytic choice; every option is joined to every option at the next choice, so any route from left to right is one specification. Region of interest (3) × head-size adjustment (6) × CAT12 image quality, race and parental education (each in or out) × diagnostic group (in or out) × stress scaling (raw or winsorized at the 95th percentile) = 576 specifications per region; the numbers along the bottom give the running count. Age, sex and puberty are in every model. Amygdala and hippocampus are analysed separately (1,152 in all). N = 187. (Moved from main-text Figure 1.)

![decision_nodes_primary.png](decision_nodes_primary.png)

**Figure S11. Decision nodes of the secondary analysis.** As the previous figure, with one more choice at the start: which of six STRAIN scores (total, acute and chronic; count and severity) measures stress. 6 × 576 = 3,456 specifications per region; the numbers along the bottom give the running count. The scores are nested (total = acute + chronic), so the six sets are not independent tests. N = 187. (Moved from main-text Figure 2.)

![decision_nodes_secondary.png](decision_nodes_secondary.png)

**Figure S12. Expanded STRAIN analysis: partial r for every score and region of interest (N = 187).** All 36 scores (count and severity; core, life domain and stressor characteristic) × 6 ROIs, adjusted for age, sex, puberty and eTIV. Shading in the region colour (red amygdala, orange hippocampus), darker = more negative partial r, saturating at −.30; zero or positive values grey. Single box = p < .05 uncorrected; double box and bold number = also survives FDR correction (q < .05) across the 108 models per region. The core rows are shown with confidence intervals in main-text Figure 4. (Moved from the main text.)

![strain_expanded_heatmap.png](strain_expanded_heatmap.png)

**Figure S13. Amygdala specification curves with covariates imputed (N = 197).** As main-text Figure 1, but with race, parental education and puberty imputed for 10 participants (m = 20); each specification pooled by Rubin's rules, and the permutation test repeated in every imputation. Each specification's 95% CI uses the complete-data standard error, 1/√(df − 1), so it ignores between-imputation variance; one specification (of 1,152 across both regions) has pooled p ≥ .05 but an interval that excludes zero.

![figure_speccurve_perm_amygdala_imputed.png](figure_speccurve_perm_amygdala_imputed.png)

**Figure S14. Hippocampal specification curves with covariates imputed (N = 197).** As main-text Figure 2, with imputation, pooling and confidence intervals as in the previous figure.

![figure_speccurve_perm_hippocampus_imputed.png](figure_speccurve_perm_hippocampus_imputed.png)

**Figure S15. Complete-case and imputed specification curves.** Top: for each ROI, the 192 primary specifications ranked by partial r at N = 187 (line) and N = 197 (points, every 6th rank). Bottom: one-sided permutation p for each ROI's median r at N = 187 (filled) and N = 197 (open), from 2,000 shuffles of stress (for N = 197, shuffled within every imputation); dotted line = .05. Medians are nearly identical in the two samples, and p is slightly lower at N = 197 in every ROI.

![figure_187_vs_197_curves.png](figure_187_vs_197_curves.png)
