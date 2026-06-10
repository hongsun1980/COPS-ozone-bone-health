# COPS Analysis Code

This folder contains the English-named, manuscript-ordered COPS analysis
scripts. Individual-level COPS data are not included.

## Script order

1. `00_prepare_exposure_data.R`
   Builds annual lag datasets and moving-average exposure objects from
   restricted COPS and environmental inputs.

2. `01_figure1_main_associations.R`
   Generates the lag pattern, Lag 0 exposure-response curve,
   sex-stratified cumulative curves and combined Figure 1.

3. `02_figure2_mediation_screen.R`
   Constructs the conservative-window exposure metric, runs the 12 candidate
   mediator models, exports aggregate results and generates Figure 2 directly
   from those results.

4. `03_figure3_age_thresholds.R`
   Performs the bidirectional age-threshold analysis and generates Figure 3.

5. `04_figure4_subgroup_analysis.R`
   Performs the age and BMI subgroup mediation analyses and generates Figure 4.

6. `05_table1_baseline_characteristics.R`
   Generates the COPS baseline-characteristics table for the final reproducible
   analysis set of 17,390 participants. The final UV-EDD variable definition
   should remain documented in the data dictionary.

7. `06_tables2_3_mediation.R`
   Generates Table 2 for binary bone-health outcomes and Table 3 for continuous
   minimum T-score.

8. `07_supplementary_figure_s1_lag0_by_sex.R`
   Generates the sex-specific Lag 0 exposure-response curves.

9. `08_supplementary_figure_s2_crossbasis_df.R`
   Repeats the cumulative exposure-response analysis using cross-basis
   degrees of freedom 2, 3 and 4.

10. `09_supplementary_figure_s3_overall_cumulative.R`
    Generates the overall-population 14-year cumulative exposure-response
    curve, with adjustment for sex.

11. `10_supplementary_figure_s8_mediation_df.R`
    Tests ALP and PINP mediation estimates across covariate spline degrees
    of freedom 2 through 6.

12. `11_supplementary_figure_s9_exposure_windows.R`
    Compares 5-, 10- and 14-year cumulative exposure windows.

13. `12_supplementary_table_s1_hormone_exclusion.R`
    Repeats the ALP and PINP mediation analyses after excluding participants
    coded as hormone-medication users (`B11_Fin == 1`). Confirm this coding
    against the final COPS data dictionary before public release.

The `archive/` directory contains repaired analyses that do not map to the
current supplementary-item definitions.

## Exposure ranges

- `85-108 ug/m3`: empirical inverse-association interval identified from the
  cumulative exposure-response curve.
- `90-105 ug/m3`: conservative inner interval used to define
  `Years_in_Window` for mediation, age-threshold and subgroup analyses.

## Restricted inputs

The scripts require authorized access to COPS individual-level data and derived
lag objects. Do not upload:

- `2026312.Rdata`;
- participant identifiers;
- individual DXA, biomarker, address or exposure records.

The public repository may contain these scripts, package metadata, a variable
dictionary and disclosure-reviewed aggregate source data.

## Output locations

The scripts use the following optional environment variables:

- `COPS_ANALYSIS_DIR`
- `COPS_RESULT_DIR`
- `COPS_FIGURE_DIR`
- `COPS_TABLE_DIR`

When unset, outputs are written under the current working directory in
`results/`, `results/figures/` and `results/tables/`.

## Current limitations

- `00_prepare_exposure_data.R` still depends on restricted upstream objects:
  `resultdata`, `data`, `final_merged`, `dt3`, `exp.lag.m` and `mean.lag`.
- The public data dictionary should document the final participant-flow and
  UV-EDD variable derivation.
- Model-specific covariates should be checked against the final Methods text.
- Confirm that `B11_Fin == 1` is the final hormone-medication-use definition
  in the COPS data dictionary.
