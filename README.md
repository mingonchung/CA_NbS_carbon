# CA_NbS_carbon

Code and derived data for Chung et al., "Protecting carbon stocks does not sustain carbon additionality in fire-prone forests", *Global Change Biology* (in revision).

Statistical matching and difference-in-differences estimates of carbon additionality and durability for protected areas (PAs), forest offsets, forest management (thinning and clearcutting), and wildfire in California forests, 1990–2025, at 30 m resolution.

Version 2.1.0 (DOI 10.5281/zenodo.24618241) reproduces Revision 2 of the manuscript. Version 2.0.0 (DOI 10.5281/zenodo.23026018) holds the code for Revision 1. Version 1.0.0 (tag `v.1.0.0`, DOI 10.5281/zenodo.17665767) holds the code for the original submission. The concept DOI 10.5281/zenodo.17665766 resolves to the latest version.

## Changes from version 2.0.0

- Forest management effects are estimated for two silvicultural classes, thinning and clearcutting (Powell, 2013). They replace the low, moderate, and high intensity strata. Each treated unit is classed from its cohort-year treatment records (`ca_config.R` section 0.7a, `ca_thin_event_class()`).
- No rematching. Thinning and clearcutting are class subsets of the matched MP-UP and MNP-UNP pairs (`restratify` mode of `9a_did_units.R` and `9b_did_panel.R`). Covariate balance within each class is written by the `strata` mode of `8b_aggregate_match.R`.
- Stage 10 was rerun for MP-UP and MNP-UNP only. Estimates for the other four pairings are unchanged from Revision 1.
- Stage 11a added. It writes the Figure 1 and Figure S1 tables, including the forest management class shares (`fig1_class_shares.csv`).
- `3c_stage_inputs.R` stages both file sets of layers that list `file_extra`, such as the CAL FIRE timber harvest plans before and after 2011.
- `download_almanac.sh` accepts layer names as arguments.

## Repository layout

```
code/   stages 1–10 and 11a, shared library, SLURM submission files
meta/   input tables, decision tables, and results
```

`code/` is flat because every script sources `file.path(Sys.getenv("HOME"), "ca_config.R")`. `meta/` is the directory `ca_meta()` resolves to when `CA_ARCHIVE` is set to the repository root.

Drawing scripts (stages 11b–11g) are not included. The estimates shown in the figures are in `meta/did_results_fig.csv.gz`.

## Pairings

| Code | Manuscript | Treatment | Business-as-usual control |
|---|---|---|---|
| UP_UNP | UP-UNP | Undisturbed PAs | Undisturbed non-PAs |
| ONP_UNP | ONP-UNP | Forest offsets, non-PAs | Undisturbed non-PAs |
| FP_UP | FP-UP | Wildfire, PAs (low, moderate, high severity) | Undisturbed PAs |
| FNP_UNP | FNP-UNP | Wildfire, non-PAs (low, moderate, high severity) | Undisturbed non-PAs |
| TP_UP | MP-UP | Forest management, PAs (thinning, clearcutting) | Undisturbed PAs |
| TNP_UNP | MNP-UNP | Forest management, non-PAs (thinning, clearcutting) | Undisturbed non-PAs |

The codes keep the TP and TNP prefixes of version 2.0.0, so file names and run IDs are unchanged. In the results files, the stratum values `Thinning` and `Clearcut` denote thinning and clearcutting.

## Stages

| Stage | Scripts | Output |
|---|---|---|
| Library | `ca_config.R`, `ca_extract.R`, `ca_clean.R` | Analytical rules, paths, and shared functions |
| 0 | `download_almanac.sh` | Wildland Almanac layers |
| 1 | `1_forest_point_grid.R` | Forest point grid on NLCD 2001 |
| 3 | `3a_*`, `3b_*`, `3c_*`, `3d_*` | Carbon, disturbance, treatment, and covariate extraction |
| 4 | `4b_clean_covariates.R` | Unit conversion, cleaning, matching covariates |
| 5 | `5a_recode_treatment.R`, `5b_recode_screen.R` | Event tables, disturbance screen |
| 6 | `6a_group_codes.R` | Treatment and control groups |
| 7 | `7_sample_grid.R` | Grid-based sampling of treated pixels |
| 8 | `8_match_pairings.R`, `8b_aggregate_match.R` (`strata` mode) | Matched samples, covariate balance, specification selection, balance within each forest management class |
| 9 | `9a_did_units.R`, `9b_did_panel.R` (`restratify` mode) | Difference-in-differences panels, forest management class per unit |
| 10 | `10a_did_attgt.R`, `10b_did_etwfe.R`, `10c_aggregate_did.R`, `10d_fig_inputs.R` | Pre-treatment trends, ATT estimates, figure windows |
| 11a | `11a_fig1_inputs.R` | Figure 1 and Figure S1 tables, forest management class shares |

Treatment effects are estimated with extended two-way fixed effects (`etwfe`). Pre-treatment trends are assessed with `att_gt` and `aggte` from the `did` package. Scripts named `*_verify_*` write a verification CSV to `meta/`. Each script opens with a header stating its inputs and outputs.

## Running

R 4.3. Packages: `terra`, `sf`, `arrow`, `dplyr`, `tidyverse`, `MatchIt`, `glmnet`, `dbarts`, `did`, `etwfe` (0.6.2), `marginaleffects` (0.32.0).

| Variable | Set to |
|---|---|
| `HOME` | `code/`, or copy `code/` into `$HOME` |
| `CA_ARCHIVE` | The repository root, so `meta/` resolves |
| `CA_SCRATCH` | A working directory for extracted data and panels |

Stages 1–10c and 11a run as SLURM array jobs. Most scripts accept `tasks` (print the array size), `probe` (checks before a full run), or no argument (run one array task). Stage 10d runs interactively. The `.sub` files carry cluster-specific partitions and log paths.

For the forest management pairings, run `Rscript 9a_did_units.R restratify` after the 9a array and submit `9b_did_panel.sub` with `CA_MODE=restratify` after the 9b array. Then run `Rscript 8b_aggregate_match.R strata` for class balance and stage 10 for TP_UP and TNP_UNP. Stage 11a runs as an array over the three land cover classes, then `Rscript 11a_fig1_inputs.R combine`. Its `check` mode compares against Revision 1 tables that are not released.

## Input data

Input datasets are publicly available and are not redistributed. Sources, periods, and resolutions are listed in Table S1 of the Supporting Information.

## meta/

| File | Contents |
|---|---|
| `knight_intensity_crosswalk.csv` | Thinning activity to intensity, from Knight et al. (2022) Tables S4–S5. Used at stages 5 and 6 for treatment eligibility and to select the records that set each unit's class. Intensity is not an estimated stratum |
| `activity_alias.csv` | Thinning activities absent from Knight et al. (2022), with assigned intensity and rationale |
| `carb_offset_start_years.csv` | CARB offset project start years |
| `screen_threshold.csv`, `nondisturbing_decision.csv`, `did_subset_levels.csv` | Decision tables written at stages 4, 6, and 10 and read by later stages |
| `match_summary_config.csv`, `match_summary_covariate.csv` | Match rates and covariate balance (SMD, VR, eCDF) |
| `match_summary_covariate_strata.csv` | Covariate balance within thinning and clearcutting for MP-UP and MNP-UNP |
| `did_units_thin_class.csv` | Matched treated units per forest management class. `stratum_knight` is the Knight et al. (2022) intensity of the records that set the class |
| `did_results.csv.gz` | ATT estimates written at stage 10c |
| `did_results_coverage.csv` | Completeness of stage 10 estimation |
| `event_support.csv`, `fig_caps.csv`, `fig_caps_rev.csv` | Event-time windows for the figures. `fig_caps_rev.csv` holds the windows 10d applied |
| `did_results_fig.csv.gz` | Estimates shown in the figures |
| `fig1_group_counts.csv`, `fig1_composition.csv`, `fig1_disturbance.csv` | Forest area by analysis group, forest type, disturbance category, ecoregion, and ownership (Figure 1) |
| `fig1_class_shares.csv` | Forest management as a share of forest area, and thinning, clearcutting, and other management as shares of forest management |
| `figS1_map_mgmt.csv.gz` | Modal class per 990 m cell (Figure S1) |

The `etwfe` and `att_gt` run manifests are not included. They retain Revision 1 run rows, which stage 10c does not read.

AGB was analyzed with and without log-transformation to estimate proportional and physical changes. GPP, tree NPP, and NEP were analyzed in physical units. AGB is in gC/m² and fluxes in gC/m²/yr.

## Contact

Min Gon Chung, Cooperative Institute for Research in Environmental Sciences, University of Colorado Boulder.
