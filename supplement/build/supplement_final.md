# Supplementary Material

**Lifetime Stress and Amygdala and Hippocampal Volume: A Multiverse Analysis in Adolescents**

Parnika Sivakumar & Jamie Hanson

Per-specification results for every model in the primary multiverse (576 specifications per region; estimate, standard error, partial *r* with 95% CI, *p* and the options at each decision node) are in the project's GitHub repository (https://github.com/jlhanson5/banda-mtl-multiverse): `TableS_full_multiverse_common_sample.csv` (N = 187) and `TableS_full_multiverse_available_case.csv` (each model fitted to everyone with data for its variables).

## Contents

**Supplementary Results**

**Supplementary Tables**

Table S1. Stress-volume associations and clinical status (Table 2 in the submitted manuscript)  
Table S2. STRAIN lifetime scores: descriptives and intercorrelations  
Table S3. Sex as a moderator of the stress-volume association (exploratory)  
Table S4. Primary multiverse: summary and permutation test  
Table S5. Variance in partial r explained by each decision node (%)  
Table S6. Primary multiverse by option at each decision node  
Table S7. Head-size adjustment: residual method vs covariate for the same measure  
Table S8. Hemisphere differences in the stress association  
Table S9. Residual diagnostics across the primary multiverse  
Table S10. Influence of outlying and high-stress participants across the multiverse  
Table S11. Influence, stability and shape in the reference specification  
Table S12. Handling the high-stress tail without excluding participants  
Table S13. Other covariate choices: coding and additional adjustment  
Table S14. Complete case (N = 187) vs covariates imputed (N = 197)  
Table S15. Secondary analysis: each STRAIN score through the primary multiverse  
Table S16. Expanded STRAIN analysis: scores used  
Table S17. Expanded STRAIN analysis: models surviving FDR correction  
Table S18. Housing-domain stress  
Table S19. Expanded STRAIN analysis: permutation tests at N = 187 and N = 197  

**Supplementary Figures**

Figure S1. Participant flow  
Figure S2. Decision nodes of the primary multiverse  
Figure S3. Decision nodes of the secondary analysis  
Figure S4. Hemisphere differences in the stress association  
Figure S5. Intercorrelations of the six STRAIN lifetime scores  
Figure S6. Expanded STRAIN analysis: partial r for every score and region of interest (N = 187)  
Figure S7. Share of specifications with p < .05 for each head-size option  
Figure S8. Change in the stress–volume association when CAT12 image quality is added as a covariate  
Figure S9. Shape and influence in the reference specification  
Figure S10. Handling the high-stress tail without dropping participants  
Figure S11. Distribution of lifetime stress severity, raw and winsorized, by diagnostic group  
Figure S12. The stress–volume association within each diagnostic group  
Figure S13. Amygdala specification curves with covariates imputed (N = 197)  
Figure S14. Hippocampal specification curves with covariates imputed (N = 197)  
Figure S15. Complete-case and imputed specification curves  

# Supplementary Results

These are the full results summarized in the main-text Results. Table and figure numbers refer to this supplement unless marked main-text.

## Analytic factors driving variability

For the amygdala, the region of interest explained most of the variance in partial r across specifications (64.6%; main-text Figure 3; Supplementary Table S5), followed by diagnostic group (14.7%) and head-size method (11.5%). The left amygdala showed the strongest association (median r = −.193; 92% of specifications significant), then the total (−.156; 58%) and the right amygdala (−.083; 3%) (Supplementary Table S6). With the hippocampus, the pattern differed. Head-size method explained the most variance (47.7%), then region of interest (24.8%). The right (−.153; 59%) and total hippocampus (−.144; 46%) showed stronger associations than the left (−.116; 7%).

*Head-size adjustment.* For both regions, most of the head-size effect came from which family of measure was used (74% of the head-size variance for the amygdala, 63% for the hippocampus). Adjusting for brain tissue (BrainSegVol or TotalGrayVol in Freesurfer) gave stronger associations (amygdala median r = −.170, 69% significant; hippocampus −.163, 70%) than no adjustment or intracranial adjustment (amygdala −.131, 42%; hippocampus −.126, 21%) (Supplementary Table S6; Supplementary Figure S7). Volume as a proportion of eTIV gave the weakest associations (amygdala −.119, hippocampus −.099). For any given measure, residualizing volume or entering the measure as a covariate gave nearly identical results (median difference in partial r ≤ .004; Supplementary Table S7).

*Diagnostic group.* Adjusting for diagnostic group attenuated the amygdala association (median r = −.168 without, −.125 with). It had little effect on the hippocampus (−.144 vs. −.133).

*Other choices.* Image quality, race, parental education and stress scaling each explained about 3% of the variance or less (Supplementary Table S5; Supplementary Figure S8).

## Hemispheric differences

Direct tests of left versus right hemisphere volumes (and stress) show few robust significant differences (Supplementary Table S8; Supplementary Figure S4). In the amygdala, the left-hemisphere association was more negative than the right in every specification (median β left − β right = −.104), but the difference reached p < .05 in only 19% of specifications (smallest p = .034), all of them adjusting for diagnostic group. In the hippocampus, the right-hemisphere association was numerically more negative (median difference .030), and the difference was not significant in any specification (smallest p = .33). The contrast between left and right significance rates therefore reflects effects of different sizes near a significance threshold more than a demonstrated hemispheric difference.

## Robustness checks

We completed a few additional analyses to further verify our results. First, we examined model assumptions, noting that residuals were close to normal (Shapiro-Wilk W ≥ .964 in every specification; skewness −.35 to .64; excess kurtosis ≤ .82), and variance was even across stress (Breusch-Pagan p < .05 in 0.2% of specifications). With heteroskedasticity-consistent standard errors, the share of significant specifications changed little: from 51% to 47% for the amygdala and from 38% to 34% for the hippocampus (Supplementary Table S9). The skew in stress therefore did not carry into the residuals. Second, robust regression strengthened the amygdala association (median r = −.177; 61% significant) and weakened the hippocampal association (−.119; 23%) (Supplementary Table S10). Removing any single participant never changed the significance of the left-amygdala reference specification (r = −.187, p = .012; leave-one-out r from −.210 to −.167). The right-hippocampus reference specification sat at the threshold (r = −.146, p = .051), and its significance changed with the removal of single participants (Supplementary Table S11; Supplementary Figure S9). Third, testing the shape of stress effects, data suggested these associations were linear. Natural-spline tests of non-linearity had p ≥ .55 (Supplementary Table S11). Finally, excluding the top 10% of stress scores reduced the median partial r to −.115 (amygdala) and −.109 (hippocampus), and significance rates fell (Supplementary Table S10). Exclusion also removes participants and narrows the range of stress, so we compared alternatives that keep everyone (Supplementary Table S12; Supplementary Figures S10 and S11). Winsorizing at the 90th or 95th percentile left the associations intact (amygdala −.148 to −.149; hippocampus −.141 to −.143). The log and rank-based transforms, which compress the tail, gave weaker associations, especially for the hippocampus (log: −.104; 19% significant). An exploratory contrast of the top stress quintile against everyone else gave the strongest hippocampal association (−.185).

## Clinical status

Replacing diagnostic group with continuous internalizing symptoms attenuated the amygdala association less than diagnostic group did (median partial r = −.138 with CBCL vs −.115 with diagnostic group), and attenuated the hippocampal association slightly more (−.116 vs −.121). Significance for the hippocampus fell mostly in the right hippocampus (42% of specifications significant with no clinical adjustment, 0% with CBCL) (Table S1). The stress association did not differ by diagnostic group in any region of interest (stress × group, F(2, 172) = 0.19 to 1.88, p = .155 to .831; Table S1; Figure S12).

## Expanded STRAIN analysis

Across 108 models per region (main-text Figure 4; all scores in Supplementary Figure S6), 49 amygdala and 23 hippocampal models reached p < .05, more than chance produced (permutation p = .005 and .033; Supplementary Table S19). After FDR correction, 27 amygdala models passed: 9 of the 18 core-score models, 11 stressor-characteristic models (interpersonal loss, physical danger, entrapment, role change) and 7 in the housing and education domains. Five hippocampal models passed, all housing scores (count or severity) (Supplementary Table S17). Housing-domain stress was the only score that survived FDR correction in both regions (Supplementary Table S18). The hippocampal result is less stable: with everyone who had stress and volume data (N = 197, puberty imputed for 3 participants), no hippocampal model passed FDR, while the amygdala results held (Supplementary Table S19).

## Supplementary analyses

None of the following changed the direction or approximate size of the associations (Supplementary Tables S13 and S14). On the same participants, two-, three- and five-category codings of race gave median r within .006 of each other; the two-category coding drops the seven participants with unknown race, which weakens the associations (amygdala −.137, hippocampus −.125). A two-level coding of parental education (four-year degree or higher vs less) gave slightly stronger associations (amygdala −.153 vs −.142; hippocampus −.140 vs −.133). Omitting puberty gave median r of −.142 (amygdala) and −.131 (hippocampus); multiple imputation of missing covariates (N = 197) gave −.143 (50% significant) and −.135 (43%) (Supplementary Figures S13 to S15); adjusting for IQ gave −.145 and −.131; and adjusting for handedness changed median r by .003 or less and left the hemisphere-difference tests unchanged.

SECTION-PORTRAIT

# Supplementary Tables

## Table S1. Stress-volume associations and clinical status (Table 2 in the submitted manuscript)

|Region of interest | No clinical adjustment (N = 186)| Diagnostic group (N = 186)| CBCL internalizing (N = 186)| Stress × group, F(2, 172) (p)|
|:------------------|--------------------------------:|--------------------------:|----------------------------:|-----------------------------:|
|Left amygdala      |                      −.189 (88%)|                −.158 (81%)|                  −.175 (81%)|                   0.19 (.831)|
|Right amygdala     |                       −.112 (2%)|                 −.055 (0%)|                   −.109 (0%)|                   1.88 (.155)|
|Total amygdala     |                      −.166 (75%)|                −.115 (21%)|                  −.155 (54%)|                   0.96 (.384)|
|Left hippocampus   |                       −.116 (4%)|                 −.108 (5%)|                  −.122 (10%)|                   0.42 (.660)|
|Right hippocampus  |                      −.142 (42%)|                −.125 (30%)|                   −.109 (0%)|                   0.74 (.479)|
|Total hippocampus  |                      −.139 (30%)|                −.124 (32%)|                  −.123 (11%)|                   0.64 (.530)|

Two samples: columns 2-4 use the 186 participants with a CBCL score, so all three clinical adjustments are compared on the same people; column 5 uses the full analytic sample (N = 187). Columns 2-4: median partial r between stress and volume (% of specifications with p < .05) across the 96 primary specifications per region of interest (head size × optional covariates × stress scaling), with no clinical covariate, with diagnostic group (control, anxiety, depression), or with CBCL internalizing (parent report, raw score). Stress × group: 2-df F test of the interaction in the reference specification (eTIV covariate; age, sex, puberty, CAT12, race, parental education; raw stress), N = 187.

## Table S2. STRAIN lifetime scores: descriptives and intercorrelations

|Score                       |Mean |SD   |Range    |Skew |1   |2   |3   |4   |5   |6   |
|:---------------------------|:----|:----|:--------|:----|:---|:---|:---|:---|:---|:---|
|1. Total severity (primary) |50.6 |37.2 |2 to 188 |0.91 |—   |.94 |.91 |.81 |.97 |.94 |
|2. Total count              |22.5 |14.3 |1 to 81  |1.07 |.93 |—   |.88 |.93 |.90 |.91 |
|3. Acute severity           |19.2 |13.3 |0 to 64  |0.85 |.90 |.89 |—   |.87 |.79 |.75 |
|4. Acute count              |12.8 |8.8  |0 to 50  |1.39 |.81 |.95 |.88 |—   |.72 |.71 |
|5. Chronic severity         |31.5 |25.8 |0 to 124 |0.97 |.98 |.89 |.79 |.72 |—   |.97 |
|6. Chronic count            |9.7  |6.7  |0 to 31  |0.60 |.94 |.90 |.76 |.72 |.96 |—   |

N = 187. Severity scores weight each stressor by its rated severity; total = acute life events + chronic difficulties. Columns 1-6: correlations, Pearson below the diagonal, Spearman above (Figure S5). The scores are nested and correlate .71 to .98, so the secondary analysis (Table S15) tests scoring choices, not independent constructs.



## Table S3. Sex as a moderator of the stress-volume association (exploratory)

|Region      |Region of interest |Girls (n = 119): median r (% p < .05) |Boys (n = 68): median r (% p < .05) |Median interaction β |Smallest interaction p |Interaction p < .05 |
|:-----------|:------------------|:-------------------------------------|:-----------------------------------|:--------------------|:----------------------|:-------------------|
|Amygdala    |All                |−.127 (10%)                           |−.181 (28%)                         |−.202                |.023                   |14%                 |
|Amygdala    |Left               |−.169 (27%)                           |−.244 (48%)                         |−.258                |.023                   |41%                 |
|Amygdala    |Right              |−.084 (0%)                            |−.104 (0%)                          |−.129                |.146                   |0%                  |
|Amygdala    |Total              |−.140 (2%)                            |−.191 (36%)                         |−.203                |.043                   |2%                  |
|Hippocampus |All                |−.083 (0%)                            |−.215 (34%)                         |−.194                |.010                   |25%                 |
|Hippocampus |Left               |−.096 (0%)                            |−.107 (0%)                          |−.053                |.361                   |0%                  |
|Hippocampus |Right              |−.070 (0%)                            |−.278 (84%)                         |−.300                |.010                   |76%                 |
|Hippocampus |Total              |−.087 (0%)                            |−.222 (18%)                         |−.194                |.061                   |0%                  |

Interaction model: volume ~ stress × sex + covariates, in every primary specification; negative interaction = more negative slope in boys. Partial r within each sex: the same specification fitted separately in girls and boys, without the sex covariate. Girls reported more stress than boys (mean 58 vs 38) and made up 80% of the depression group. The interaction test has limited power.



## Table S4. Primary multiverse: summary and permutation test

|Region      |Median r |Range          |p < .05          |Permutation p (median r) |Permutation p (number significant) |Available-case median r (% p < .05) |
|:-----------|:--------|:--------------|:----------------|:------------------------|:----------------------------------|:-----------------------------------|
|Amygdala    |−.149    |−.233 to −.033 |294 of 576 (51%) |.016                     |.017                               |−.150 (52%)                         |
|Hippocampus |−.136    |−.186 to −.050 |216 of 576 (38%) |.023                     |.024                               |−.139 (40%)                         |

576 specifications per region (3 regions of interest × 6 head-size methods × 8 optional-covariate sets × diagnostic group in/out × stress raw/winsorized), all fitted to the same 187 participants; age, sex and puberty are in every model. Effect size = partial r; it was negative in all 576 specifications for both regions. Permutation: stress shuffled 2,000 times, the same shuffle applied to every specification (Simonsohn et al., 2020); one-sided p = (1 + number of permutations at least as extreme) / 2,001. Available case: each model uses everyone with complete data on its own variables (N = 187-194).



## Table S5. Variance in partial r explained by each decision node (%)

|Decision node                         |Amygdala |Hippocampus |
|:-------------------------------------|:--------|:-----------|
|Region of interest (left/right/total) |64.6     |24.8        |
|Head-size method                      |11.5     |47.7        |
|CAT12                                 |< 0.1    |0.2         |
|Race                                  |< 0.1    |0.1         |
|Parental education                    |1.1      |2.3         |
|Diagnostic group                      |14.7     |< 0.1       |
|Stress scaling                        |0.3      |3.2         |
|Interactions                          |7.6      |21.7        |

Sequential sums of squares from a main-effects model of partial r across the 576 specifications per region; the design is fully crossed and balanced, so the main effects are orthogonal. Interactions = variance left after all main effects. Of the variance due to head-size method, 74% (amygdala) and 63% (hippocampus) lies between the two families (none or intracranial vs brain tissue) rather than among methods within a family.



## Table S6. Primary multiverse by option at each decision node

|Decision node       |Option                                   | Specifications per region|Amygdala: median r (range) |Amygdala: % p < .05 |Hippocampus: median r (range) |Hippocampus: % p < .05 |
|:-------------------|:----------------------------------------|-------------------------:|:--------------------------|:-------------------|:-----------------------------|:----------------------|
|Region of interest  |Left                                     |                       192|−.193 (−.233 to −.138)     |92%                 |−.116 (−.155 to −.050)        |7%                     |
|                    |Right                                    |                       192|−.083 (−.149 to −.033)     |3%                  |−.153 (−.186 to −.085)        |59%                    |
|                    |Total                                    |                       192|−.156 (−.213 to −.095)     |58%                 |−.144 (−.185 to −.071)        |46%                    |
|Head-size family    |Brain tissue (BrainSegVol, TotalGrayVol) |                       192|−.170 (−.233 to −.068)     |69%                 |−.163 (−.186 to −.106)        |70%                    |
|                    |None or intracranial (eTIV)              |                       384|−.131 (−.222 to −.033)     |42%                 |−.126 (−.181 to −.050)        |21%                    |
|Head-size method    |None                                     |                        96|−.144 (−.222 to −.033)     |44%                 |−.124 (−.181 to −.086)        |36%                    |
|                    |eTIV covariate                           |                        96|−.145 (−.211 to −.045)     |50%                 |−.135 (−.166 to −.102)        |27%                    |
|                    |Residualized on eTIV                     |                        96|−.141 (−.205 to −.047)     |50%                 |−.135 (−.160 to −.096)        |22%                    |
|                    |Proportion of eTIV                       |                        96|−.119 (−.166 to −.046)     |25%                 |−.099 (−.136 to −.050)        |0%                     |
|                    |BrainSegVol covariate                    |                        96|−.178 (−.233 to −.070)     |71%                 |−.164 (−.186 to −.118)        |73%                    |
|                    |TotalGrayVol covariate                   |                        96|−.168 (−.218 to −.068)     |67%                 |−.158 (−.186 to −.106)        |67%                    |
|CAT12 image quality |Out                                      |                       288|−.149 (−.233 to −.038)     |52%                 |−.135 (−.185 to −.050)        |37%                    |
|                    |In                                       |                       288|−.147 (−.232 to −.033)     |50%                 |−.137 (−.186 to −.057)        |38%                    |
|Race                |Out                                      |                       288|−.150 (−.233 to −.033)     |52%                 |−.137 (−.186 to −.050)        |40%                    |
|                    |In                                       |                       288|−.147 (−.232 to −.034)     |50%                 |−.135 (−.186 to −.050)        |35%                    |
|Parental education  |Out                                      |                       288|−.154 (−.233 to −.040)     |54%                 |−.142 (−.186 to −.063)        |44%                    |
|                    |In                                       |                       288|−.142 (−.215 to −.033)     |48%                 |−.133 (−.185 to −.050)        |31%                    |
|Diagnostic group    |Out                                      |                       288|−.168 (−.233 to −.065)     |60%                 |−.144 (−.186 to −.050)        |46%                    |
|                    |In                                       |                       288|−.125 (−.207 to −.033)     |42%                 |−.133 (−.186 to −.086)        |29%                    |
|Stress scaling      |Raw                                      |                       288|−.148 (−.231 to −.033)     |50%                 |−.132 (−.175 to −.050)        |30%                    |
|                    |Winsorized 95th                          |                       288|−.149 (−.233 to −.036)     |52%                 |−.143 (−.186 to −.058)        |45%                    |

Each row pools every specification that uses that option: median partial r (range across those specifications) and the % with p < .05. N = 187.



## Table S7. Head-size adjustment: residual method vs covariate for the same measure

|Measure      |Approach   |Amygdala    |Hippocampus |
|:------------|:----------|:-----------|:-----------|
|None         |None       |−.144 (44%) |−.124 (36%) |
|eTIV         |Covariate  |−.145 (50%) |−.135 (27%) |
|             |Residual   |−.141 (50%) |−.135 (22%) |
|             |Proportion |−.119 (25%) |−.099 (0%)  |
|BrainSegVol  |Covariate  |−.178 (71%) |−.164 (73%) |
|             |Residual   |−.178 (68%) |−.164 (73%) |
|TotalGrayVol |Covariate  |−.168 (67%) |−.158 (67%) |
|             |Residual   |−.167 (67%) |−.159 (69%) |

Cells: median partial r (% p < .05) across the 96 primary specifications that use each treatment. Covariate = the measure entered in the model; residual = volume residualized on the measure before analysis; proportion = volume / eTIV. N = 187.



## Table S8. Hemisphere differences in the stress association

|Region      |Diagnostic group |Stress scaling  | Specifications|Median β left |Median β right |Median difference (left − right) |Smallest p |% p < .05 |
|:-----------|:----------------|:---------------|--------------:|:-------------|:--------------|:--------------------------------|:----------|:---------|
|Amygdala    |Out              |Raw             |             48|−.174         |−.092          |−.080                            |.094       |0%        |
|Amygdala    |Out              |Winsorized 95th |             48|−.176         |−.100          |−.075                            |.120       |0%        |
|Amygdala    |In               |Raw             |             48|−.184         |−.061          |−.123                            |.034       |54%       |
|Amygdala    |In               |Winsorized 95th |             48|−.193         |−.074          |−.120                            |.045       |21%       |
|Hippocampus |Out              |Raw             |             48|−.098         |−.132          |.034                             |.376       |0%        |
|Hippocampus |Out              |Winsorized 95th |             48|−.106         |−.142          |.037                             |.326       |0%        |
|Hippocampus |In               |Raw             |             48|−.121         |−.146          |.027                             |.543       |0%        |
|Hippocampus |In               |Winsorized 95th |             48|−.133         |−.168          |.033                             |.465       |0%        |

Difference-score models: z(adjusted left volume) − z(adjusted right volume) regressed on z(stress) and the specification's covariates. The stress coefficient equals β left − β right, and its test is equivalent to a hemisphere × stress interaction that lets covariate effects differ by hemisphere. N = 187.



## Table S9. Residual diagnostics across the primary multiverse

|Region of interest |Stress scaling  |Shapiro-Wilk p < .05 |Median W |Median residual skew |Breusch-Pagan p < .05 |% p < .05, OLS |% p < .05, HC3 |
|:------------------|:---------------|:--------------------|:--------|:--------------------|:---------------------|:--------------|:--------------|
|Left amygdala      |Raw             |5%                   |.991     |.22                  |0%                    |93%            |92%            |
|Left amygdala      |Winsorized 95th |10%                  |.991     |.25                  |1%                    |91%            |83%            |
|Right amygdala     |Raw             |18%                  |.989     |.22                  |0%                    |0%             |2%             |
|Right amygdala     |Winsorized 95th |19%                  |.988     |.23                  |0%                    |6%             |1%             |
|Total amygdala     |Raw             |17%                  |.994     |.13                  |0%                    |58%            |56%            |
|Total amygdala     |Winsorized 95th |17%                  |.993     |.16                  |1%                    |58%            |46%            |
|Left hippocampus   |Raw             |2%                   |.989     |−.24                 |0%                    |0%             |1%             |
|Left hippocampus   |Winsorized 95th |4%                   |.989     |−.24                 |0%                    |15%            |12%            |
|Right hippocampus  |Raw             |0%                   |.994     |.19                  |0%                    |51%            |44%            |
|Right hippocampus  |Winsorized 95th |0%                   |.994     |.20                  |0%                    |67%            |54%            |
|Total hippocampus  |Raw             |0%                   |.996     |−.08                 |0%                    |40%            |40%            |
|Total hippocampus  |Winsorized 95th |0%                   |.995     |−.08                 |0%                    |53%            |50%            |

96 specifications per row. Shapiro-Wilk test of the OLS residuals; Koenker-Breusch-Pagan test of heteroskedasticity; share of specifications with stress p < .05 using OLS standard errors vs HC3 heteroskedasticity-consistent standard errors. Regression makes no assumption about the distribution of stress itself. N = 187.



## Table S10. Influence of outlying and high-stress participants across the multiverse

|Region      |Stress scaling  |OLS (N = 187) |Robust MM regression (N = 187) |Top 5% of stress dropped (N = 177) |Top 10% dropped (N = 168) |
|:-----------|:---------------|:-------------|:------------------------------|:----------------------------------|:-------------------------|
|Amygdala    |Raw             |−.148 (50%)   |−.171 (57%)                    |−.115 (16%)                        |−.115 (14%)               |
|Amygdala    |Winsorized 95th |−.149 (52%)   |−.180 (65%)                    |−.116 (15%)                        |−.113 (12%)               |
|Hippocampus |Raw             |−.132 (30%)   |−.112 (16%)                    |−.115 (6%)                         |−.109 (7%)                |
|Hippocampus |Winsorized 95th |−.143 (45%)   |−.123 (30%)                    |−.115 (9%)                         |−.102 (4%)                |

Cells: median partial r (% p < .05) across the 288 specifications per region and stress scaling. Robust regression: robustbase::lmrob, setting KS2014 (one non-converged fit excluded). Dropping the highest stress scores also narrows the range of stress; Table S12 gives alternatives that keep everyone.



## Table S11. Influence, stability and shape in the reference specification

|Region of interest |Partial r (p) | Influential (Cook's D > 4/n)|r without them (p) |Leave-one-out r range | Single removals changing p < .05|Non-linearity p (spline vs linear) |
|:------------------|:-------------|----------------------------:|:------------------|:---------------------|--------------------------------:|:----------------------------------|
|Left amygdala      |−.187 (.012)  |                            9|−.207 (.007)       |−.210 to −.167        |                                0|.989                               |
|Right amygdala     |−.102 (.174)  |                           11|−.063 (.421)       |−.124 to −.070        |                                0|.929                               |
|Total amygdala     |−.159 (.033)  |                           11|−.154 (.047)       |−.180 to −.132        |                                4|.970                               |
|Left hippocampus   |−.105 (.162)  |                           10|−.086 (.268)       |−.122 to −.087        |                                0|.553                               |
|Right hippocampus  |−.146 (.051)  |                           18|−.082 (.305)       |−.162 to −.120        |                               67|.794                               |
|Total hippocampus  |−.135 (.072)  |                           12|−.089 (.253)       |−.152 to −.112        |                                3|.737                               |

Reference specification: eTIV covariate; age, sex, puberty, CAT12, race and parental education; raw stress; no diagnostic group; N = 187. Leave-one-out: each participant removed in turn. Non-linearity: natural spline (3 df) vs linear stress term, F test.



## Table S12. Handling the high-stress tail without excluding participants

|Stress version    |Amygdala                    |Hippocampus                 |
|:-----------------|:---------------------------|:---------------------------|
|Raw (reference)   |−.148 (−.180 to −.107); 50% |−.132 (−.154 to −.112); 30% |
|Winsorized 95th   |−.149 (−.184 to −.116); 52% |−.143 (−.165 to −.123); 45% |
|Winsorized 90th   |−.148 (−.179 to −.113); 52% |−.141 (−.163 to −.120); 44% |
|log(x + 1)        |−.132 (−.169 to −.094); 35% |−.104 (−.138 to −.078); 19% |
|Rank-based normal |−.143 (−.180 to −.106); 48% |−.124 (−.151 to −.100); 30% |
|Tertiles (trend)  |−.149 (−.180 to −.116); 51% |−.098 (−.127 to −.076); 8%  |
|Quintiles (trend) |−.142 (−.180 to −.108); 46% |−.140 (−.161 to −.116); 38% |
|Top 20% vs rest   |−.129 (−.160 to −.098); 39% |−.185 (−.196 to −.162); 84% |

All N = 187; 288 raw-stress specifications per region in each row. Cells: median partial r (interquartile range); % p < .05. Top 20% vs rest is exploratory: its cut-point was chosen after inspecting stress-quintile means.



## Table S13. Other covariate choices: coding and additional adjustment

|Check                |Version                                                  |N   | Specifications per region|Amygdala    |Hippocampus |
|:--------------------|:--------------------------------------------------------|:---|-------------------------:|:-----------|:-----------|
|Race coding          |Three categories: White, non-White, unknown (multiverse) |187 |                       288|−.147 (50%) |−.135 (35%) |
|                     |Two categories (unknown race excluded)                   |180 |                       288|−.137 (43%) |−.125 (18%) |
|                     |Five categories                                          |187 |                       288|−.151 (52%) |−.133 (29%) |
|Parental education   |Three levels (multiverse)                                |187 |                       288|−.142 (48%) |−.133 (31%) |
|                     |Two levels (four-year degree or higher vs less)          |187 |                       288|−.153 (52%) |−.140 (41%) |
|Puberty              |Adjusted (primary)                                       |187 |                       576|−.149 (51%) |−.136 (38%) |
|                     |Not adjusted                                             |187 |                       576|−.142 (48%) |−.131 (28%) |
|IQ (WASI-II)         |Not adjusted (primary)                                   |187 |                       576|−.149 (51%) |−.136 (38%) |
|                     |Adjusted                                                 |187 |                       576|−.145 (50%) |−.131 (31%) |
|Handedness (Chapman) |Not adjusted (primary)                                   |187 |                       576|−.149 (51%) |−.136 (38%) |
|                     |Laterality index adjusted                                |187 |                       576|−.148 (50%) |−.135 (37%) |
|                     |Right- or mixed-hand writers only                        |166 |                       576|−.130 (28%) |−.140 (33%) |

Cells: median partial r (% p < .05). Race and parental education rows use the 288 primary specifications per region that adjust for that covariate; other rows use all 576. Each block compares versions on the same participants, except two-category race, which excludes the 7 participants with unknown race. IQ: sum of age-normed WASI-II Vocabulary and Matrix Reasoning T-scores. Handedness: Chapman Handedness Inventory laterality index. Adjusting for handedness did not change the hemisphere-difference tests (Table S8): amygdala median difference −.105 with vs −.104 without; no hippocampal difference reached p < .05 either way.



## Table S14. Complete case (N = 187) vs covariates imputed (N = 197)

|Region of interest |N = 187: median r (% p < .05) |N = 187: permutation p |N = 197: median r (% p < .05) |N = 197: permutation p |Specifications changing p < .05 |
|:------------------|:-----------------------------|:----------------------|:-----------------------------|:----------------------|:-------------------------------|
|Left amygdala      |−.193 (92%)                   |.005                   |−.195 (97%)                   |.003                   |10 of 192                       |
|Right amygdala     |−.083 (3%)                    |.128                   |−.081 (5%)                    |.109                   |4 of 192                        |
|Total amygdala     |−.156 (58%)                   |.017                   |−.156 (59%)                   |.009                   |2 of 192                        |
|Left hippocampus   |−.116 (7%)                    |.051                   |−.120 (11%)                   |.045                   |7 of 192                        |
|Right hippocampus  |−.153 (59%)                   |.019                   |−.164 (76%)                   |.012                   |33 of 192                       |
|Total hippocampus  |−.144 (46%)                   |.022                   |−.152 (63%)                   |.020                   |32 of 192                       |

N = 197: everyone with stress, volumes, age and sex; race, parental education and puberty imputed with mice (m = 20; imputation model includes stress and hemispheric volumes); estimates pooled by Rubin's rules, partial r on the Fisher-z scale. 192 primary specifications per region of interest. Permutation p: one-sided, for the median r, 2,000 shuffles of stress (at N = 197, applied in every imputation). Figures S13 to S15.



## Table S15. Secondary analysis: each STRAIN score through the primary multiverse

|STRAIN score             |Region of interest |Amygdala     |Hippocampus |
|:------------------------|:------------------|:------------|:-----------|
|Total severity (primary) |All                |−.149 (51%)  |−.136 (38%) |
|                         |Left               |−.193 (92%)  |−.116 (7%)  |
|                         |Right              |−.083 (3%)   |−.153 (59%) |
|                         |Total              |−.156 (58%)  |−.144 (46%) |
|Total count              |All                |−.191 (74%)  |−.132 (35%) |
|                         |Left               |−.233 (100%) |−.093 (0%)  |
|                         |Right              |−.116 (27%)  |−.161 (75%) |
|                         |Total              |−.197 (96%)  |−.138 (31%) |
|Acute severity           |All                |−.167 (71%)  |−.132 (34%) |
|                         |Left               |−.194 (100%) |−.094 (0%)  |
|                         |Right              |−.115 (27%)  |−.158 (74%) |
|                         |Total              |−.172 (87%)  |−.138 (27%) |
|Acute count              |All                |−.184 (75%)  |−.099 (4%)  |
|                         |Left               |−.215 (100%) |−.053 (0%)  |
|                         |Right              |−.126 (31%)  |−.131 (12%) |
|                         |Total              |−.188 (94%)  |−.100 (0%)  |
|Chronic severity         |All                |−.125 (34%)  |−.127 (28%) |
|                         |Left               |−.175 (73%)  |−.113 (11%) |
|                         |Right              |−.054 (0%)   |−.135 (38%) |
|                         |Total              |−.130 (30%)  |−.132 (34%) |
|Chronic count            |All                |−.165 (54%)  |−.148 (53%) |
|                         |Left               |−.213 (100%) |−.122 (18%) |
|                         |Right              |−.082 (3%)   |−.169 (76%) |
|                         |Total              |−.168 (58%)  |−.156 (65%) |

Each score replaces total severity in all 576 primary specifications per region (192 per region of interest), same participants and models. Cells: median partial r (% p < .05). The total-severity rows are the primary analysis. N = 187.



## Table S16. Expanded STRAIN analysis: scores used

|Score                         |Family         |Metric   |% exposed |r with total severity |
|:-----------------------------|:--------------|:--------|:---------|:---------------------|
|Total                         |Core           |Severity |100%      |1.00                  |
|Acute                         |Core           |Severity |99%       |.90                   |
|Chronic                       |Core           |Severity |96%       |.98                   |
|Total                         |Core           |Count    |100%      |.93                   |
|Acute                         |Core           |Count    |99%       |.81                   |
|Chronic                       |Core           |Count    |96%       |.94                   |
|Housing                       |Life domain    |Severity |44%       |.64                   |
|Education                     |Life domain    |Severity |98%       |.90                   |
|Treatment/health              |Life domain    |Severity |83%       |.76                   |
|Marital/partner               |Life domain    |Severity |60%       |.57                   |
|Financial                     |Life domain    |Severity |51%       |.65                   |
|Legal/crime                   |Life domain    |Severity |30%       |.51                   |
|Other relationships           |Life domain    |Severity |80%       |.88                   |
|Guardian/parent relationships |Life domain    |Severity |65%       |.47                   |
|Death                         |Life domain    |Severity |38%       |.52                   |
|Life-threatening situations   |Life domain    |Severity |57%       |.70                   |
|Housing                       |Life domain    |Count    |44%       |.56                   |
|Education                     |Life domain    |Count    |98%       |.74                   |
|Treatment/health              |Life domain    |Count    |83%       |.63                   |
|Marital/partner               |Life domain    |Count    |60%       |.50                   |
|Financial                     |Life domain    |Count    |51%       |.50                   |
|Legal/crime                   |Life domain    |Count    |30%       |.40                   |
|Other relationships           |Life domain    |Count    |80%       |.79                   |
|Guardian/parent relationships |Life domain    |Count    |65%       |.41                   |
|Death                         |Life domain    |Count    |38%       |.51                   |
|Life-threatening situations   |Life domain    |Count    |57%       |.65                   |
|Interpersonal loss            |Characteristic |Severity |95%       |.82                   |
|Physical danger               |Characteristic |Severity |74%       |.80                   |
|Humiliation                   |Characteristic |Severity |92%       |.88                   |
|Entrapment                    |Characteristic |Severity |93%       |.90                   |
|Role change/reversal          |Characteristic |Severity |89%       |.87                   |
|Interpersonal loss            |Characteristic |Count    |95%       |.74                   |
|Physical danger               |Characteristic |Count    |74%       |.72                   |
|Humiliation                   |Characteristic |Count    |92%       |.71                   |
|Entrapment                    |Characteristic |Count    |93%       |.86                   |
|Role change/reversal          |Characteristic |Count    |89%       |.76                   |

Count and severity scores for the core summary (total, acute, chronic), 10 life domains and 5 social-psychological characteristics; N = 187. The work and reproduction domains were omitted because few participants were exposed (4% and 0.5%).



## Table S17. Expanded STRAIN analysis: models surviving FDR correction

|Region      |Score                |Metric   |Region of interest |Partial r [95% CI]   |p      |FDR q |
|:-----------|:--------------------|:--------|:------------------|:--------------------|:------|:-----|
|Amygdala    |Housing              |Count    |Left               |−.285 [−.413, −.146] |< .001 |.010  |
|Amygdala    |Housing              |Count    |Total              |−.260 [−.391, −.120] |< .001 |.019  |
|Amygdala    |Total                |Count    |Left               |−.254 [−.385, −.113] |< .001 |.019  |
|Amygdala    |Acute                |Count    |Left               |−.245 [−.377, −.104] |< .001 |.019  |
|Amygdala    |Physical danger      |Severity |Left               |−.244 [−.376, −.102] |< .001 |.019  |
|Amygdala    |Interpersonal loss   |Count    |Total              |−.235 [−.368, −.094] |.001   |.020  |
|Amygdala    |Physical danger      |Count    |Left               |−.232 [−.365, −.090] |.002   |.020  |
|Amygdala    |Acute                |Severity |Left               |−.229 [−.362, −.086] |.002   |.020  |
|Amygdala    |Acute                |Count    |Total              |−.226 [−.359, −.084] |.002   |.020  |
|Amygdala    |Total                |Count    |Total              |−.225 [−.358, −.082] |.002   |.020  |
|Amygdala    |Interpersonal loss   |Count    |Left               |−.223 [−.357, −.081] |.002   |.020  |
|Amygdala    |Housing              |Severity |Left               |−.223 [−.357, −.081] |.002   |.020  |
|Amygdala    |Chronic              |Count    |Left               |−.223 [−.356, −.080] |.002   |.020  |
|Amygdala    |Entrapment           |Count    |Left               |−.217 [−.351, −.074] |.003   |.024  |
|Amygdala    |Acute                |Severity |Total              |−.216 [−.350, −.073] |.003   |.024  |
|Amygdala    |Physical danger      |Severity |Total              |−.212 [−.347, −.069] |.004   |.027  |
|Amygdala    |Total                |Severity |Left               |−.209 [−.343, −.066] |.005   |.029  |
|Amygdala    |Interpersonal loss   |Count    |Right              |−.207 [−.342, −.064] |.005   |.030  |
|Amygdala    |Role change/reversal |Count    |Left               |−.204 [−.339, −.061] |.006   |.032  |
|Amygdala    |Housing              |Severity |Total              |−.202 [−.338, −.059] |.006   |.032  |
|Amygdala    |Interpersonal loss   |Severity |Total              |−.200 [−.335, −.056] |.007   |.033  |
|Amygdala    |Physical danger      |Count    |Total              |−.200 [−.335, −.056] |.007   |.033  |
|Amygdala    |Interpersonal loss   |Severity |Left               |−.199 [−.334, −.055] |.007   |.033  |
|Amygdala    |Education            |Count    |Left               |−.197 [−.333, −.053] |.008   |.034  |
|Amygdala    |Housing              |Count    |Right              |−.189 [−.325, −.045] |.011   |.046  |
|Amygdala    |Education            |Severity |Left               |−.184 [−.321, −.040] |.012   |.050  |
|Amygdala    |Chronic              |Count    |Total              |−.184 [−.321, −.040] |.012   |.050  |
|Hippocampus |Housing              |Severity |Total              |−.251 [−.382, −.109] |< .001 |.035  |
|Hippocampus |Housing              |Count    |Right              |−.237 [−.369, −.095] |.001   |.035  |
|Hippocampus |Housing              |Severity |Left               |−.237 [−.369, −.095] |.001   |.035  |
|Hippocampus |Housing              |Severity |Right              |−.234 [−.366, −.092] |.001   |.035  |
|Hippocampus |Housing              |Count    |Total              |−.231 [−.364, −.089] |.002   |.035  |

Benjamini-Hochberg FDR (q < .05) across the 108 models per region (36 scores × left, right, total); covariates age, sex, puberty and eTIV; N = 187. 27 amygdala and 5 hippocampal models. Figure 4 and Figure S6 show all models.



## Table S18. Housing-domain stress

*A. Housing stress by diagnostic group (N = 187)*

|Group      |n   |Any housing stressor |Mean housing count |Mean total stress severity |
|:----------|:---|:--------------------|:------------------|:--------------------------|
|Control    |59  |25%                  |0.37               |21.1                       |
|Anxiety    |69  |45%                  |1.48               |57.3                       |
|Depression |59  |61%                  |1.76               |72.4                       |
|All        |187 |44%                  |1.22               |50.6                       |

*B. Checks on the housing association (stressor count)*

|Model                               |N   |Left amygdala  |Right amygdala |Total amygdala |Left hippocampus |Right hippocampus |Total hippocampus |
|:-----------------------------------|:---|:--------------|:--------------|:--------------|:----------------|:-----------------|:-----------------|
|Base (age, sex, puberty, eTIV)      |187 |−.285 (< .001) |−.189 (.011)   |−.260 (< .001) |−.195 (.008)     |−.237 (.001)      |−.231 (.002)      |
|+ diagnostic group                  |187 |−.265 (< .001) |−.161 (.031)   |−.234 (.002)   |−.187 (.012)     |−.223 (.003)      |−.220 (.003)      |
|+ group, race, parental education   |187 |−.259 (< .001) |−.154 (.040)   |−.227 (.002)   |−.182 (.016)     |−.221 (.003)      |−.216 (.004)      |
|+ other STRAIN stress               |187 |−.223 (.003)   |−.156 (.036)   |−.207 (.005)   |−.171 (.021)     |−.198 (.007)      |−.197 (.008)      |
|+ other stress and diagnostic group |187 |−.222 (.003)   |−.159 (.033)   |−.209 (.005)   |−.168 (.024)     |−.195 (.009)      |−.194 (.009)      |
|Any housing stressor (0/1)          |187 |−.288 (< .001) |−.195 (.008)   |−.265 (< .001) |−.228 (.002)     |−.249 (< .001)    |−.255 (< .001)    |
|log(1 + score)                      |187 |−.299 (< .001) |−.199 (.007)   |−.273 (< .001) |−.215 (.003)     |−.252 (< .001)    |−.250 (< .001)    |
|Exposed only (dose)                 |82  |−.192 (.092)   |−.133 (.246)   |−.177 (.122)   |−.097 (.398)     |−.155 (.175)      |−.136 (.234)      |
|Robust MM regression                |187 |−.286 (< .001) |−.182 (.014)   |−.253 (< .001) |−.189 (.011)     |−.231 (.002)      |−.222 (.002)      |
|Top 10% housing scores dropped      |172 |−.203 (.008)   |−.118 (.127)   |−.177 (.022)   |−.104 (.179)     |−.197 (.010)      |−.162 (.035)      |
|Acute housing events only           |187 |−.247 (< .001) |−.168 (.023)   |−.228 (.002)   |−.136 (.067)     |−.214 (.004)      |−.189 (.011)      |
|Chronic housing difficulties only   |187 |−.236 (.001)   |−.147 (.048)   |−.210 (.004)   |−.237 (.001)     |−.176 (.017)      |−.218 (.003)      |
|Within Control                      |59  |−.157 (.251)   |−.163 (.235)   |−.180 (.189)   |−.116 (.401)     |−.220 (.106)      |−.183 (.181)      |
|Within Anxiety                      |69  |−.386 (.001)   |−.272 (.029)   |−.355 (.004)   |−.300 (.015)     |−.306 (.013)      |−.324 (.009)      |
|Within Depression                   |59  |−.235 (.084)   |−.038 (.784)   |−.151 (.271)   |−.087 (.527)     |−.178 (.193)      |−.144 (.294)      |


Panel B: partial r (p) between the STRAIN housing stressor count and each region of interest. Base covariates: age, sex, puberty, eTIV; each row adds to or changes the base model. Other STRAIN stress = total severity minus housing severity. Exposed only = participants with any housing stressor (tests dose among the exposed).



## Table S19. Expanded STRAIN analysis: permutation tests at N = 187 and N = 197

|Region      |Sample          |   N|Median r |Permutation p (median) |Models p < .05 |Permutation p (count) | Models FDR q < .05|Permutation p (FDR count) |
|:-----------|:---------------|---:|:--------|:----------------------|:--------------|:---------------------|------------------:|:-------------------------|
|Amygdala    |Complete case   | 187|−.141    |.003                   |49 of 108      |.005                  |                 27|.005                      |
|Amygdala    |Puberty imputed | 197|−.137    |.004                   |51 of 108      |.005                  |                 31|.007                      |
|Hippocampus |Complete case   | 187|−.108    |.028                   |23 of 108      |.033                  |                  5|.018                      |
|Hippocampus |Puberty imputed | 197|−.107    |.029                   |29 of 108      |.025                  |                  0|1.000                     |

108 models per region (36 scores × 3 regions of interest), covariates age, sex, puberty and eTIV. N = 197: everyone with stress, volumes, age and sex, puberty imputed for 3 (m = 20, Rubin's rules). Permutation: all 36 scores shuffled together across participants (keeping their correlations), 2,000 times; one-sided p. Permutation p (FDR count) = 1.000 for the hippocampus at N = 197 because no hippocampal model passed FDR, so every shuffle is at least as extreme as the observed count of 0.






SECTION-LANDSCAPE

# Supplementary Figures

## Figure S1. Participant flow

From enrolment in BANDA (N = 215) to the analytic sample with complete data on all variables (N = 187). Dashed boxes: the two missing-data sensitivity samples.

![](supplement/build/flow_diagram.png){width=5.12in}

## Figure S2. Decision nodes of the primary multiverse

Each column is one analytic choice; every option is joined to every option at the next choice, so any route from left to right is one specification. Region of interest (3) × head-size adjustment (6) × CAT12 image quality, race and parental education (each in or out) × diagnostic group (in or out) × stress scaling (raw or winsorized at the 95th percentile) = 576 specifications per region; the numbers along the bottom give the running count. Age, sex and puberty are in every model. Amygdala and hippocampus are analysed separately (1,152 in all). N = 187. (Figure 1 in the submitted manuscript.)

![](supplement/build/decision_nodes_primary.png){width=6.50in}

## Figure S3. Decision nodes of the secondary analysis

As the previous figure, with one more choice at the start: which of six STRAIN scores (total, acute and chronic; count and severity) measures stress. 6 × 576 = 3,456 specifications per region; the numbers along the bottom give the running count. The scores are nested (total = acute + chronic), so the six sets are not independent tests. N = 187. (Figure 2 in the submitted manuscript.)

![](supplement/build/decision_nodes_secondary.png){width=6.50in}

## Figure S4. Hemisphere differences in the stress association

For each of the 192 head-size × covariate specifications per region, the difference between the left and right stress coefficients (left minus right volume regressed on stress, with the same covariates), with 95% CI. Full colour = left and right differ at p < .05; pale = p ≥ .05 (red = amygdala, orange = hippocampus). Negative values = stronger association on the left. N = 187.

![](supplement/build/laterality_differences.png){width=6.50in}

## Figure S5. Intercorrelations of the six STRAIN lifetime scores

Lower left (blue): Pearson correlations of the raw scores. Upper right (brown): Spearman rank correlations, which are not driven by the few very high scores. The two triangles are drawn apart because they report different coefficients; the diagonal names each score. Events = acute stressors; difficulties = chronic. All correlations lie between .71 and .98, so the six scores carry largely overlapping information. N = 187.

![](supplement/build/strain_intercorrelations.png){width=5.51in}

## Figure S6. Expanded STRAIN analysis: partial r for every score and region of interest (N = 187)

All 36 scores (count and severity; core, life domain and stressor characteristic) × 6 ROIs, adjusted for age, sex, puberty and eTIV. Shading in the region colour (red amygdala, orange hippocampus), darker = more negative partial r, saturating at −.30; zero or positive values grey. Single box = p < .05 uncorrected; double box and bold number = also survives FDR correction (q < .05) across the 108 models per region. The core rows are shown with confidence intervals in main-text Figure 4. (Moved from the main text.)

![](supplement/build/strain_expanded_heatmap.png){width=4.64in}

## Figure S7. Share of specifications with p < .05 for each head-size option

For each region of interest and head-size option, the percentage of its 32 primary specifications (CAT12, race, parental education, diagnostic group, stress scaling) with p < .05. The no-adjustment specifications are not the strongest: their median partial r is weaker than the median across all options in every region of interest. The highest rates come from adjusting for brain volume or grey matter, two measures that contain the regions of interest themselves. Among the conventional options (no adjustment, eTIV covariate, proportion, residual), left amygdala is p < .05 in 75–100% of specifications, while the proportion method gives no p < .05 result outside the left amygdala. N = 187.

![](supplement/build/headsize_pct_sig.png){width=6.50in}

## Figure S8. Change in the stress–volume association when CAT12 image quality is added as a covariate

For each of the 576 pairs of primary specifications that are identical except for CAT12 image quality (288 per region), the partial r with CAT12 minus the partial r without it. The largest change is .0077; the two sets of estimates correlate at .998, and 10 of the 576 pairs fall on different sides of p = .05. Adding CAT12 moves amygdala estimates very slightly toward zero and hippocampal estimates very slightly away from it. The CAT12 choice therefore adds little independent variation, and the effective multiverse is smaller than its nominal size. N = 187.

![](supplement/build/cat12_change.png){width=6.50in}

## Figure S9. Shape and influence in the reference specification

Covariate-adjusted volume (eTIV covariate + age, sex, puberty, CAT12 quality, race, parental education) against raw STRAIN total stress severity for each region of interest. Coloured line = linear fit; dashed = loess; large points = stress-quintile means (±1 SE). Each panel reports the linear partial r, the robust (MM-estimation) partial r, the partial r after dropping participants with Cook's distance > 4/n, and the test of a natural spline (3 df) against the linear fit. N = 187.

![](supplement/build/influence_shape.png){width=6.50in}

## Figure S10. Handling the high-stress tail without dropping participants

For each ROI, the share of its 96 specifications (head size × covariates × diagnostic group) with p < .05 under eight ways of scaling stress, all at N = 187. Shaded column = raw stress (the reference). Lines: solid = left, dashed = right, dot-dash = total; red = amygdala, orange = hippocampus. Effect sizes for every method are in Supplementary Table S12.

![](supplement/build/tail_alternatives.png){width=6.50in}

## Figure S11. Distribution of lifetime stress severity, raw and winsorized, by diagnostic group

STRAIN Total Lifetime Stressor Severity in the analytic sample, stacked by diagnostic group (Control n = 59, median 15; Anxiety n = 69, median 52; Depression n = 59, median 70). Left: raw scores, as used in the primary analyses (skewness 0.91). Right: scores winsorized at the 95th percentile (113), the alternative stress scaling in the multiverse; 10 participants above the cut-off are set to 113. Groups differ in stress severity (Kruskal-Wallis p < .001). N = 187.

![](supplement/build/stress_distribution.png){width=6.50in}

## Figure S12. The stress–volume association within each diagnostic group

Volume for each region of interest adjusted for age, sex, puberty, CAT12 image quality, race, parental education and eTIV (not for stress or diagnostic group), against raw STRAIN total stress severity. Coloured lines = least-squares fit within each group (Control n = 59, Anxiety n = 69, Depression n = 59); dashed = fit across everyone. The stress effect did not differ by group in any region of interest (stress × group, 2 df F test in the reference specification: p = .155 to .831). Within-group partial r was negative in the control (−.10 to −.26) and depression (−.12 to −.32) groups for every region of interest and near zero in the anxiety group (−.10 to .11); with 59–69 participants per group, these within-group estimates are imprecise. N = 187.

![](supplement/build/group_within_between.png){width=6.50in}

## Figure S13. Amygdala specification curves with covariates imputed (N = 197)

As main-text Figure 1, but with race, parental education and puberty imputed for 10 participants (m = 20); each specification pooled by Rubin's rules, and the permutation test repeated in every imputation. Each specification's 95% CI uses the complete-data standard error, 1/√(df − 1), so it ignores between-imputation variance; one specification (of 1,152 across both regions) has pooled p ≥ .05 but an interval that excludes zero.

![](supplement/build/figure_speccurve_perm_amygdala_imputed.png){width=6.50in}

## Figure S14. Hippocampal specification curves with covariates imputed (N = 197)

As main-text Figure 2, with imputation, pooling and confidence intervals as in the previous figure.

![](supplement/build/figure_speccurve_perm_hippocampus_imputed.png){width=6.50in}

## Figure S15. Complete-case and imputed specification curves

Top: for each ROI, the 192 primary specifications ranked by partial r at N = 187 (line) and N = 197 (points, every 6th rank). Bottom: one-sided permutation p for each ROI's median r at N = 187 (filled) and N = 197 (open), from 2,000 shuffles of stress (for N = 197, shuffled within every imputation); dotted line = .05. Medians are nearly identical in the two samples, and p is slightly lower at N = 197 in every ROI.

![](supplement/build/figure_187_vs_197_curves.png){width=6.44in}

