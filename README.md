# Lifetime Stress and Amygdala and Hippocampal Volume: A Multiverse Analysis in Adolescents

Code, model-level results and figures for the revised manuscript (BANDA data, N = 187).

The analysis fits every defensible combination of analytic choices (stress measure, volume metric, head-size correction, covariate set, sample) and tests the whole set of estimates against permutation nulls, rather than reporting one model.

## What is here

| Folder | Contents |
|---|---|
| `analysis/` | The analysis scripts, `01` to `38`, numbered in run order. `00_data.R` builds the analytic sample; `fns.R` and `strain_expanded_figs.R` hold shared functions that other scripts source. |
| `analysis/variants/` | Figure-design explorations (prefixed `v`), kept for the record. The final figures do not depend on them. |
| `analysis/retired/` | `supplement_tables.R`, replaced by `38_tables.R`. It stops on purpose. |
| `checks/` | Side checks (head-size methods, hemisphere splits, agreement with the submitted results). |
| `tools/` | Python builders for the table and supplement Word files. |
| `output/` | Model-level results (CSV), logs and figure PNGs written by `analysis/`. |
| `output/main_tables/` | Main-text tables (Markdown and Word). |
| `figures/` | Final main and supplementary figures. `figures/INDEX.csv` maps each figure to the script that draws it, with a SHA-256 checksum. |
| `supplement/` | The Supplementary Material (`Supplementary_Material.docx`), its figures, and the full multiverse results (`TableS_full_multiverse_*.csv`). `supplement_tables_map.csv` maps the final table numbers to their working names. Tables and figures are numbered in order of first citation; `tools/renumber_supp.py` holds the mapping from the build order. |
| `submitted/` | Model-level results from the originally submitted analysis, used by `checks/verify_core_vs_original.R`. |

No participant-level data are included. Two columns that named the single most influential participant and their stress score were removed from `output/influence_cooks.csv` and `output/tail_leave_one_out.csv`, and from the scripts that write them (`04_influence.R`, `05_tail_alternatives.R`), to comply with NDA data use terms.

## Data

The data come from the Boston Adolescent Neuroimaging of Depression and Anxiety (BANDA) study, released through the NIMH Data Archive (NDA). Access requires an approved NDA Data Use Certification. Place the files below in `data/`, which is git-ignored.

`data/` (prepared files):

- `BANDA_aseg_stats.txt` — FreeSurfer 7.1 `aseg` volumes, one row per participant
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

Each script sources `analysis/00_data.R` and `analysis/fns.R` itself. The permutation scripts take several hours on one core.

To build the Word files after the R scripts:

```bash
python3 tools/build_table_docs.py
python3 tools/build_supplement.py
```

These need pandoc (tested with 3.14).

Software: R 4.6.2 with dplyr 1.2.1, tidyr 1.3.2, purrr 1.2.2, readr 2.2.0, broom 1.0.13, ggplot2 4.0.3, patchwork 1.3.2, lme4 2.0.6, robustbase 0.99.7, sandwich 3.1.3, mice 3.19.0 and knitr 1.51.

## License

Code is released under the MIT License (`LICENSE`). Results, figures and the supplement (`output/`, `figures/`, `supplement/`, `submitted/`) are released under CC BY 4.0 (`LICENSE-outputs`). The BANDA data are not covered by either license and remain under NDA terms.
