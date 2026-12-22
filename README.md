# Influenza HA Haplotype Representativeness Analysis

R scripts for analysing the representativeness of influenza hemagglutinin (HA) haplotype surveillance at the University of Michigan (UOM) relative to the broader US population. This project tracks how amino-acid haplotypes at high-frequency mutation sites are detected over time at UOM compared with the rest of the US, across H1 and H3 subtypes and multiple flu seasons (2021–2024).

## Repository structure

```
.
├── functions_pick_strains_functions.R   # Core utility functions (sequence I/O, haplotypes, entropy, delays, downsampling)
├── state_analysis_functions.R           # Functions and setup data for state-level haplotype detection analysis
├── regression_FUNCTIONS.R               # Helper functions for regression data prep, column derivation, and model fitting
├── plot_functions.R                     # Shared plotting helpers (forest plots, scatter plots, model summary tables)
├── predictors_for_regression.R          # Prepare external predictor variables (ILINet, Census, distance, sequencing counts)
├── prep_nexstrain_michigan_v2.R         # Prepare Michigan sequences for Nextstrain builds (GISAID + GenBank merging)
│
├── numbers_for_paper.R                  # Sequence counts quoted in the manuscript
│
│   # --- Choosing the mutation frequency threshold ---
├── script0_empirical_mut_freq.R         # Empirical mutation frequency distributions, to justify the haplotype threshold
│
│   # --- Analysis pipeline (run in order) ---
├── script1_getMuts_michigan_US_subsampling_FINAL.R   # Step 1: Identify mutation sites & define haplotypes
├── script2_detecting_haplos_later_FINAL.R            # Step 2: Track cross-season haplotype detection
├── script3_haplotype_stats_FINAL.R                   # Step 3: Compute coverage metrics & detection delays
├── script4_bigRegression_FINAL.R                     # Step 4: Logistic & linear regression on haplotype detection
│
│   # --- Sensitivity & extended analyses ---
├── script5_downsamplingAnalysis.R    # Downsampling Michigan sequences to test robustness
├── script6_epitopeAnalysis.R         # Repeat analysis restricted to antigenic epitope sites
├── script7_otherStateProxies.R       # Extend analysis to all US states as Michigan proxies
├── script8_stateAUC_analysis.R       # State-level AUC computation & regression
├── script9_rarefaction_analysis.R    # Rarefaction / iNEXT coverage analysis
│
│   # --- Manuscript figures and tables (run after the scripts above) ---
└── plotting/                         # One script per figure or table, see "Figures" below
```

## Pipeline overview

0. **Threshold choice** (`script0`): Computes the empirical frequency of non-dominant amino acids at every HA site, per subtype and season, to show where the candidate thresholds fall in the real distribution. The main analysis uses a threshold of 0.05. Sensitivity analyses use 0.01, 0.025, 0.1, 0.15 and 0.2 (set in `script0`, `script1`, `script5`, `script6`, `script7`, `script9` and `phylosamp.R`).

1. **Sequence processing** (`script1`): Reads influenza HA sequences, identifies high-frequency mutation sites, and extracts amino-acid haplotypes for UOM and the rest of the US. Computes Shannon entropy and builds ranked haplotype frequency tables per subtype, threshold, and season.

2. **Cross-season detection** (`script2`): Applies mutation site definitions from Step 1 across all seasons to track when each haplotype is first observed in the US vs. UOM.

3. **Haplotype statistics** (`script3`): Updates first-detection dates across seasons and computes coverage metrics (p50, p90) and counts of haplotypes missing from Michigan.

4. **Regression analysis** (`script4` + `regression_FUNCTIONS.R` + `predictors_for_regression.R`): Fits logistic (detection yes/no) and linear (delay) regression models to identify predictors of haplotype detection and delay (e.g., haplotype frequency, epidemic timing, season, subtype). Produces forest plots of model coefficients.

5. **Sensitivity analyses**:
   - `script5`: Downsamples Michigan sequences at varying proportions to assess robustness of results.
   - `script6`: Repeats the full pipeline restricted to antigenic epitope sites on HA.
   - `script7`: Extends the haplotype representativeness analysis to all US states, comparing each state's detection performance.
   - `script8`: Computes AUC of cumulative haplotype coverage over detection delay per state, fits regression models, and compares observed vs. null distributions.

6. **Rarefaction** (`script9`): Uses iNEXT to estimate haplotype diversity coverage and determine the number of sequences needed for 95% coverage.

## Where Michigan is excluded from the comparator

"Michigan" in the focal analyses means the sequences generated at UOM. The national comparator is defined by `is_comparator()` in `functions_pick_strains_functions.R`, which drops UOM sequences and every other sequence from the state of Michigan (sequences with no state are kept).

**Michigan excluded from the comparator**
- `script0`: empirical mutation frequencies.
- `script1`: choice of mutation sites, haplotype frequencies and first national detection dates.
- `script2` and `script3`: national first and last detection dates.
- `script4`: regressions use the no-Michigan tables from `script3`.
- `script5` (downsampling) and `script6` (epitopes): comparator frequencies and first detection dates.
- `script9`: the number of sequences needed to cover 95% of national diversity.

**Michigan left in the comparator**
- `script7` and `script8` (state comparisons): site selection and the national comparator for every state include Michigan (`create_mut_df(..., excludeMichigan = FALSE)`).
- `script9`: state-level coverage is computed against the full US distribution, because state counts are obtained by subtracting the `script7` "no state" distributions.
- The `haploDF_wMich_*` tables and the all-sequence entropy are descriptive and are not used as the comparator.

For H1, the pooled "2021.2022.2023.2024" runs leave out 2021 (only 82 sequences) in `script1`, `script5`, `script6` and `script7`. The label is unchanged because later scripts look for that exact string.

## Helper scripts

- **`functions_pick_strains_functions.R`**: Core functions used across the pipeline — sequence translation, haplotype extraction, entropy calculation, detection delay tracking, and downsampling utilities.
- **`state_analysis_functions.R`**: Per-state sequence counts, Michigan downsampling functions, and state comparison plotting utilities.
- **`regression_FUNCTIONS.R`**: Data preparation, predictor joining, and model fitting routines shared by the regression scripts.
- **`plot_functions.R`**: Shared plotting functions for forest plots, faceted scatter plots, and regression summary tables.
- **`predictors_for_regression.R`**: Processes ILINet surveillance data, US Census population estimates, geographic distances to Michigan, and per-state sequencing counts into output CSVs (`episize_stats.csv`, `state_metrics.csv`, `state_seq_numbers.csv`).
- **`prep_nexstrain_michigan_v2.R`**: Combines GISAID and GenBank sequences, deduplicates, assigns US state labels and Michigan flags, and produces Nextstrain input files (`epi.tsv` and FASTA).

## Figures

The scripts in `plotting/` are numbered in the order of the manuscript. They read the pipeline outputs and write figures to `haplo_stats4/figures/`. Every script that makes figures (including `script0`, `script4`, `script9`, `phylosamp.R` and `additional_plots.R`) calls `fig_start("<script name>")` at the top, `save_fig()` for each figure and `fig_finish()` at the end (all defined in `plot_functions.R`). Each figure is saved as a 300-dpi jpg in its own subfolder, `haplo_stats4/figures/<script name>/`, and one pdf with all the figures of that script (one per page) is written to `haplo_stats4/figures/<script name>.pdf`. The folder is set once, by `fig_root` in `plot_functions.R`.

| Script | Figure | Needs |
|---|---|---|
| `01_fig1_sequence_counts.R` | Figure 1: sequence counts per state, season and subtype | raw Nextstrain tables |
| `02_fig2_haplotype_summary.R` | Figure 2: haplotype length, example cumulative curve, haplotypes covering 50% and 90% of isolates | `script1`, `script3`, `script4` |
| `03_fig3_michigan_delays_entropy.R` | Figure 3: Michigan detection delays and entropy (and supplementary versions) | `script1`, `script4` |
| `04_fig4_downsampling.R` | Figure 4: effect of downsampling | `script5` |
| `05_fig5_state_AUC.R` | Figure 5: AUC per state | `script8` |
| `06_figS1_detection_delay_michigan.R` | Supplementary Figure 1: delay to detection in Michigan | `script4` |
| `07_supTables.R` | Supplementary table of delay summary statistics (`TableSx_delaySummaryStats.csv`) | `script4` |

The rarefaction figure and tables (`FigS2_rarefaction_states.jpg`, `TableS2_...csv` and `TableS3_...csv`) are written by `script9`.

Output files are named in one way across all scripts:
- `Fig<number>_<description>.jpg` for main figures, with `_poster` added for poster versions and `Fig4A`, `Fig4B` for single panels.
- `FigS<number>_<description>` and `TableS<number>_<description>` for supplementary figures and tables (`x` in place of the number while it is undecided).
- `Extra_<description>` for plots that are not in the manuscript. The epitope analysis adds `epitope_` after `Extra_`.

Additional plots that are not in the main manuscript figures:
- `08_forest_plots_regression.R`: forest plots from the `script4` regression models.
- `09_summary_plots_main_or_epitope.R` and `10_delay_plots_main_or_epitope.R`: summary and delay plots for the main analysis, or the epitope analysis if `analysis_type` is set to `"epitope"`.
- `11_state_delays_comparison.R` and `12_state_cumulative_haplotype_proportion.R`: state comparison plots (`script7` and `script8` outputs).
- `13_sequence_source_uom_vs_other.R`: sequence counts by source (UOM versus other).

## Dependencies

Key R packages required:

- **Bioinformatics**: `bioseq`, `Biostrings`, `ape`
- **Data wrangling**: `dplyr`, `tidyr`, `purrr`, `stringr`, `readr`, `reshape2`, `tibble`, `lubridate`
- **Plotting**: `ggplot2`, `ggpubr`, `ggforce`, `viridisLite`, `scales`, `patchwork`
- **Statistics**: `lme4`, `car`, `performance`, `effectsize`, `broom`, `pracma`
- **Diversity**: `iNEXT`

## Data

Input data (FASTA files and processed CSVs) are not included in this repository. Sequences were obtained from GISAID and GenBank.

The analysis expects data files in a directory structure under `Representativeness/`:
- `haplo_stats3/H1_ALLmuts.rds` and `H3_ALLmuts.rds` are the input sequence tables. They are read by every script but never rewritten.
- `haplo_stats4/` holds all outputs of the current analysis (Michigan excluded from the comparator, main threshold 0.05). Subfolders are `reps/` (downsampling), `epitopeAnalysis/`, `stateProxyAnalysis/`, `detectionDelay_regModels/` and `figures/`.
- Earlier runs (`haplo_stats3` and before) are not overwritten.

## Author

M Ragonnet-Cronin, 2024
