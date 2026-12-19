# SglyLUAD analysis code

Code, supplementary tables and glycan models for the article

> Balasundar A. **Separating glycoform change from protein abundance in lung adenocarcinoma: a site-level glycoproteomic reanalysis of the CPTAC cohort.** (under review, 2026)

The code reproduces every result, table and figure of the article from public files. Intact glycopeptide, protein, RNA and phosphosite data of the CPTAC lung adenocarcinoma cohort (110 tumours and 101 adjacent normal lung samples, 101 pairs) are reanalysed at glycoform and glycosite level. Each glycoform is tested on the unadjusted values and after adjustment for the abundance of its protein, with pre-specified labels (Changed, Equivalent, Inconclusive), null and planted-effect controls, and a test of whether structural features of the glycosite (AlphaFold) rank the changed sites better than abundance does. Added analyses cover data checks, sample composition, within-site change, biosynthetic steps, glycan traits and enzymes, variance decomposition, structure and glycan type, receptor phosphosites, enrichment and a cell-surface atlas with Re-Glyco models, survival in TCGA LUAD, single-cell localisation of the enzymes, and the analyses added at peer review.

Author: Anishkiran Balasundar, Independent Researcher, Kanyakumari district, Tamil Nadu, India. ORCID [0009-0007-7056-5356](https://orcid.org/0009-0007-7056-5356)

## Contents

```
Codework_SglyLUAD/
  README.md                 this file
  LICENSE                   MIT licence (code)
  CITATION.cff              how to cite this archive
  .zenodo.json              Zenodo metadata
  requirements.txt          Python packages (versions used)
  install_R_packages.R      R packages
  scripts/                  analysis scripts SglyLUAD_01 to SglyLUAD_28 (run in number order)
  data/README_data.md       every input file: where it goes, where it comes from, its md5
  results/reglyco/          Re-Glyco models of the nine cell-surface proteins (Supplementary Figures S9C and S10 of the article)
  results/tables/           19b_reglyco_filled_run1.tsv (Re-Glyco choices and results, filled by hand from the web runs)
  supplementary/            Supplementary Tables S1 to S28 of the article (four workbooks)
  supplementary/first_submission/
                            the first-submission workbook of Tables S1 and S2, read by script 27
```

## Software

Analyses were run on Windows with the versions below.

| Software | Version |
|---|---|
| R | 4.6.0; limma 3.68.3, lme4 2.0.6, Matrix 1.7.5, survival 3.8.6, ggplot2 4.0.3, patchwork 1.3.2, ragg 1.5.2, readxl 1.5.0; also parallel (base R), openxlsx, writexl, ggrepel, scales, systemfonts, ggtext and pdftools (versions not recorded) |
| Python | 3.14.0; numpy 2.3.5, pandas 3.1.0, h5py 3.16.0 |
| Web tool | Re-Glyco (GlycoShape), October 2026 |

```
python -m pip install -r requirements.txt
Rscript install_R_packages.R
```

Figures of the first submission use Times New Roman; figures of the revised article use Arial.

## Folder set-up

1. Put this folder anywhere. All paths are relative to it.
2. Place the input files as listed in `data/README_data.md`.
3. Script 06 and two inputs of scripts 19 and 27 come from the SqnPAN code (the companion study, same author: https://github.com/AK2002GIT/SqnPAN, archived at https://doi.org/10.5281/zenodo.24184204). Put the SqnPAN folder next to this one and name it `SqnPAN`, or set the environment variable `SQNPAN_ROOT` to its full path. Script 06 imports three SqnPAN helper files and reads the AlphaFold tables that the SqnPAN scripts write (`data/README_data.md` lists them).
4. R scripts find this folder from the working directory: in RStudio, set the working directory to this folder and run `source("scripts/<script>")`. With `Rscript scripts/<script>` the folder is found from the script's location. The environment variable `SGLYLUAD_ROOT` overrides both. Python scripts find the folder from their own location.

The scripts create `data/processed/`, `results/logs/`, `results/tables/` and the figure folders.

## Run order

Each script checks the md5 of its inputs and stops when a check fails. A later step refuses to run until the verdict or gate file of the step before it exists. Read the header of each script before running it: it holds the pre-specification, the sections and how to run them.

| Step | Command | What it does |
|---|---|---|
| 1 | `source("scripts/SglyLUAD_01_structure_check.R")` | Structure of the glycoform, protein and Table S1 files; sample matching |
| 2 | `source("scripts/SglyLUAD_02_preprocess.R")` | Sample table, protein adjustment, missing-value filter, comparison groups, site table |
| 3 | `source("scripts/SglyLUAD_03_controls_B.R")` | Controls P1 to P4 of the glycoform tests (published truth, natural null, planted effects, power) |
| 3b | `scripts/SglyLUAD_03_controls_B_seed3.R` | Stability check of P1 to P4 with a third seed (post hoc; run from the `# SECTION 2:` heading to the end, as its header says) |
| 4 | `source("scripts/SglyLUAD_04_tumour_vs_normal.R")` | Primary analysis: paired tumour vs normal test of every glycoform, unadjusted and protein-adjusted |
| 5 | `source("scripts/SglyLUAD_05_subgroups.R")` | Subgroup comparisons (EGFR, KRAS, STK11, KEAP1, clusters, stage) |
| 6 | `python scripts/SglyLUAD_06_structure_features.py all` | Maps each glycosite to UniProt and AlphaFold; pLDDT, relative solvent exposure, domain, distance to functional sites |
| 7 | `source("scripts/SglyLUAD_07_controls_C.R")` | Control P5 of the structure vs abundance test |
| 8 | `source("scripts/SglyLUAD_08_ranking_test_C.R")` | Primary analysis: do structural features rank the changed sites better than abundance? |
| 9 | `source("scripts/SglyLUAD_09_crosscheck_diff.R")` | Cross-check with the tumour vs normal tables of the Glycoprotein-Notebook authors |
| 10 | `source("scripts/SglyLUAD_10_data_checks.R")` | Data checks 1 to 3: replicate tumours, per-sample shifts, plex |
| 11 | `source("scripts/SglyLUAD_11_composition.R")` | Sample composition (stromal and immune scores), part 1 |
| 12 | `source("scripts/SglyLUAD_12_fair_retest_C.R")` | Fair re-test of the structure vs abundance result; composition part 2; uncentred-matrix check |
| 13 | `source("scripts/SglyLUAD_13_within_site.R")` | Glycoform change within a site |
| 14 | `source("scripts/SglyLUAD_14_step_map.R")` | Biosynthetic step map between compositions |
| 15 | `source("scripts/SglyLUAD_15_traits_enzymes.R")` | Glycan traits and glycosylation enzymes |
| 16 | `source("scripts/SglyLUAD_16_decompose.R")` | Variance decomposition: gene, site and glycoform parts |
| 17 | `source("scripts/SglyLUAD_17_structure_glycan.R")` | Structure of the site and the glycan types seen there |
| 18 | `source("scripts/SglyLUAD_18_receptor_phospho.R")` | Receptor glycoforms and phosphosites (EGFR, ERBB2, MET) |
| 19 | `source("scripts/SglyLUAD_19_enrich_atlas.R")` | Enrichment (part 1), shortlist (part 2), cell-surface atlas and Re-Glyco input (part 3); manual step below |
| 20 | `source("scripts/SglyLUAD_20_survival.R")` | Survival layer in TCGA LUAD |
| 21 | `source("scripts/SglyLUAD_21_celltype_enzymes.R")` | Single-cell localisation of the enzymes (Human Lung Cell Atlas); runs `SglyLUAD_21_extract.py` |
| 25 | `source("scripts/SglyLUAD_25_figures.R")` | Figures, Tables 1 and 2 and the supplementary tables of the first submission |
| 27 | `source("scripts/SglyLUAD_27_revision.R")` | Analyses added at peer review; revised workbook of Tables S1 and S2 |
| 28 | `source("scripts/SglyLUAD_28_figures_revision.R")` | Figures 1 to 5 and Supplementary Figures S1 to S13 of the article |

Files ending in `_helpers.R`, `_core.R` or `_vc.R` hold shared functions and are not run on their own. Numbers 22 to 24 and 26 are not included: 22 and 23 were earlier versions of the figure code that script 25 replaces, 24 drew the graphical abstract, and 26 formatted manuscript files for a journal.

## Manual step

**Re-Glyco** (step 19, Supplementary Figures S9C and S10). Script 19 writes `results/tables/19_reglyco_input_run1.tsv` (UniProt ID, Asn position, observed composition, plain description). For each site a representative glycan was chosen by a fixed rule (core fucose, α2-6 sialic acid, antennae from the composition), and the AlphaFold model was glycosylated in Re-Glyco (GlycoShape). The choices and results were filled in by hand in `results/tables/19b_reglyco_filled_run1.tsv`, and the outputs are in `results/reglyco/<gene>/` (the ICAM1 models are in `ICAM/`). Scripts 25 and 28 read both.

## Supplementary table numbers

Script 25 writes the supplementary sheets with the numbers of the first submission. The tables of the article are the same sheets renumbered by first citation, in four workbooks (`supplementary/`); script 27 writes the revised workbook of Tables S1 and S2. Article number (sheet number from script 25):

S1 (S28), S2 (S1), S3 (S2), S4 (S15), S5 (S8), S6 (S9), S7 (S11), S8 (S10), S9 (S12), S10 (S14), S11 (S13), S12 (S27), S13 (S3), S14 (S4), S15 (S5), S16 (S6), S17 (S7), S18 (S16), S19 (S18), S20 (S19), S21 (S20), S22 (S21), S23 (S22), S24 (S23), S25 (S17), S26 (S24), S27 (S25), S28 (S26).

Script 28 writes the figures with the numbers of the article.

## Notes for reading the code

- **Pre-specification.** The header of each analysis script holds its dated pre-specification (question, rules, controls, seeds, labels), written before the result was computed. Decision codes such as 1A or 2B name the option chosen at each point. Changes made after a first run are dated amendments in the same header and are called post hoc. "Analysis plan" is the study plan; its sections, rules and amendments are described in the Supplementary Methods.
- **Labels.** Glycoform tests: Changed (FDR < 0.05 and |log2 fold change| ≥ 0.58, up or down), Equivalent (paired TOST within ±0.32 log2 at FDR < 0.05), otherwise Inconclusive. A comparison whose power control fails is labelled "Inconclusive, test not sensitive".
- **Codes used in the code.** B: the glycoform tests (tumour vs normal and subgroups). C: the test of structure against abundance for ranking the changed sites. P1 to P5: the controls of B and C (published truth POSTN N599, natural null by swapped labels, planted effects, power, control of C). S4 and S3: four- and three-feature structural scores (mean percentile rank of pLDDT, relative solvent exposure, location in a UniProt domain and, for S4, nearness to an annotated functional site). A_adj, A_unadj, A_comp and A_unc: abundance rankings (protein-adjusted, unadjusted, composition-adjusted, uncentred). Unadjusted and adjusted matrices are `unadj` and `adj`; `_cc` is the complete-case model with sex, smoking and purity. Figures and tables use plain names for all of these.
- **File names.** Scripts carry the SglyLUAD prefix and a serial number. The files they write keep the prefix `<serial>_` of the step that made them (for example `04_TvN_glycoform_run1.tsv` from SglyLUAD_04), because later scripts and the md5 checks refer to these names. `_run1` and `_run2` are two runs of the same seed set, which must give identical output.
- **Seeds.** Every random step uses a fixed seed from a block named in the script header; seed blocks are at least 100,000 apart and the scripts check that they do not overlap.
- **md5 checks.** Scripts check the md5 of their inputs, and several check the md5 of the helper files they source (for example SglyLUAD_04_helpers.R checks SglyLUAD_03_helpers.R). Editing those files, or a change of line endings, makes the check stop the run; `.gitattributes` keeps the files byte for byte in git.
- **Test options.** Variables such as `ROOT_TEST17`, `TEST_N17`, `MOCK17`, `TEST_N18` and `SKIP_MD5_18` exist for quick test runs only; they are not set for the reported results.
- **Run time.** Most scripts take minutes on a laptop; the resampling controls (scripts 03, 07, 12, 17 and 21) and the single-cell extraction take longer. Each header gives the expected time.
- **Marked text.** `[assumed]` marks a fact written without a cited source; the code checks it where it can (for example that the glycan strings read N#H#F#S#G#).

## Licence

The code is released under the MIT licence (`LICENSE`). The supplementary workbooks and the Re-Glyco model files are released under CC BY 4.0. Values derived from third-party resources keep the terms of their providers (see `data/README_data.md`); the Re-Glyco folders carry the GlycoShape attribution file.

## Citation

Please cite the article and this archive (see `CITATION.cff`).
