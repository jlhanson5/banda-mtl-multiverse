# Lifetime Stress and Amygdala and Hippocampal Volume: A Multiverse Analysis in Adolescents

Code, model-level results and figures for the revised manuscript (BANDA data, N = 187).

The analysis fits every combination of five defensible analytic choices (region of interest, head-size adjustment, optional covariates, adjustment for diagnostic group, and stress scaling), giving 576 models per region, and tests the whole set of estimates against a permutation null rather than reporting one model. Age, sex and puberty are in every model.

## Main figures

Participant flow (Supplementary Figure S1):

![Participant flow](figures/supplement/S01_flow_diagram.png)

Specification curves for the amygdala (Figure 1) and the hippocampus (Figure 2): each specification's partial correlation between stress and volume, next to what 2,000 random shuffles of stress produce.

![Figure 1: amygdala specification curves](figures/main/Figure1_speccurve_amygdala.png)

![Figure 2: hippocampal specification curves](figures/main/Figure2_speccurve_hippocampus.png)

## What is here

**Results for every specification** are in two files at the top of the repository:

- `all_specifications_N187.csv`: every model in the primary multiverse (576 specifications per region), each fitted to the same 187 participants. These are the results reported in the paper.
- `all_specifications_available_case.csv`: the same models, each fitted to everyone with data for its variables (N = 187 to 194).

Each row gives the estimate, standard error, partial r with its 95% CI, p, N and the option chosen at each decision node.


| Folder | Contents |
|---|---|
| `analysis/` | The analysis scripts, `00` to `38`, numbered in run order. `00_data.R` builds the analytic sample. |
| `analysis/helpers/` | Code that the numbered scripts source and that never runs on its own: `fns.R` (specification grid and model helpers), `strain_expanded_figs.R` (figure functions for the expanded STRAIN analysis) and `paths.R` (where each kind of output is written). |
| `checks/` | Side checks behind statements in the paper and response letter, numbered: `01` reproduces the submitted t statistics, `02` explains the change in the share of significant specifications since submission, `03` compares the residual and covariate head-size methods, `04` gives the regions' share of the brain-tissue measures. |
| `tools/` | Python builders for the table and supplement Word files. |
| `output/results/` | Model-level results (CSV) written by `analysis/`. |
| `output/figures/` | Figure PNGs as drawn, before copying to `figures/`. |
| `output/tables/` | Table 1, and the clinical-status table that became Supplementary Table S1 (built as `table2`). |
| `output/logs/` | Run logs and R session information. |
| `figures/` | Final main and supplementary figures. Main-text Figures 1–4 are also given as vector PDFs (`figures/main/*.pdf`). `figures/INDEX.csv` maps each figure to the script that draws it, with a SHA-256 checksum of the PNG. |
| `supplement/` | The Supplementary Material (`Supplementary_Material.docx`). Tables and figures are numbered in order of first citation. The scripts and source files use earlier, provisional numbers; `tools/renumber_supp.py` converts them when the supplement is built, and `supplement/tables/supplement_tables_map.csv` and `supplement/build/LOCKED_figures.csv` list both. |
| `supplement/tables/` | The supplementary tables in Markdown and Word, and `supplement_tables_map.csv`, which maps the final table numbers to their working names. |
| `supplement/build/` | Sources for the supplement: the Supplementary Results text, figure captions, the figure PNGs and `LOCKED_figures.csv` (their checksums). |
| `submitted/` | Model-level results from the first submission of this paper, kept for comparison. That analysis had a different design: 384 specifications per region, stress as the outcome and volume as the predictor, and a sample size that varied from model to model. These files are read by `checks/01_verify_core_vs_original.R` and `checks/02_decompose_sig_drop.R`. |

No participant-level data are included. Two columns that named the single most influential participant and their stress score were removed from `output/results/influence_cooks.csv` and `output/results/tail_leave_one_out.csv`, and from the scripts that write them (`04_influence.R`, `05_tail_alternatives.R`), to comply with NDA data use terms.

## Data

The data come from the Boston Adolescent Neuroimaging of Depression and Anxiety (BANDA) study, released through the NIMH Data Archive (NDA). The BANDA team released the structural images; FreeSurfer processing was run by the authors of this paper, not by the BANDA team, so the volumes used here are not part of the BANDA release. Access requires an approved NDA Data Use Certification. Place the files below in `data/`, which is git-ignored.

`data/` (prepared files):

- `BANDA_aseg_stats.txt` — FreeSurfer 7.1 `aseg` volumes, one row per participant (processed by the authors)
- `BANDA_CAT12_Grades.csv` — CAT12 image-quality grades
- `demographics02_edited.txt`, `ndar_subject01_edited.txt`, `strain01_edited.txt`, `tanner_sms01_edited.txt` — the NDA structures of the same names after cleaning (the NDA description row is removed, and some files are re-saved as CSV or have rows dropped)

`data/nda_raw/` (NDA structures as downloaded):

- `cbcl01.txt`, `chaphand01.txt`, `ksads_diagnoses01.txt`, `ndar_subject01.txt`, `strain01.txt`, `wasi201.txt`

For the exact preparation of the edited, `aseg` and CAT12 files, contact the authors.

## Running

Run every script from the repository root, in numeric order:

```r
source("analysis/01_core_multiverse.R")
```

Scripts that fit models source `analysis/00_data.R` themselves; figure and table scripts read the saved results in `output/results/`. Comments that cite reviewer comments use the form R1.4 (Reviewer 1, comment 4). The permutation scripts take several hours on one core.

To build the Word files after the R scripts:

```bash
python3 tools/build_table_docs.py
python3 tools/build_supplement.py
```

These need pandoc (tested with 3.14).

Software: R 4.6.2 with dplyr 1.2.1, tidyr 1.3.2, purrr 1.2.2, readr 2.2.0, broom 1.0.13, ggplot2 4.0.3, patchwork 1.3.2, lme4 2.0.6, robustbase 0.99.7, sandwich 3.1.3, mice 3.19.0 and knitr 1.51.

## License

Code is released under the MIT License (`LICENSE`). Results, figures and the supplement (`all_specifications_*.csv`, `output/`, `figures/`, `supplement/`, `submitted/`) are released under CC BY 4.0 (`LICENSE-outputs`). The BANDA data are not covered by either license and remain under NDA terms.
