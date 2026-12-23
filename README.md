# Poverty, uninsurance and deaths involving drug poisoning in US counties

Code for

> Mengyan Jing and Sounak Chakraborty. "Poverty, uninsurance and deaths involving drug poisoning in US counties: a support-aware spatial analysis." Manuscript, 2026.

The model is a Bayesian spatial additive model for log county mortality rates with smooth main effects and one interaction. The model uses all included counties. We display the fitted interaction at supported covariate combinations and compare three reference levels for the same fit.

## Three ways to run the code

Install [R](https://cran.r-project.org) 4.2 or later, open a terminal in this folder and run one of these commands. The first two use base R, need no downloads and no county data.

```sh
Rscript --vanilla run.R check       # the main reported results, from saved outputs: a few seconds
Rscript --vanilla run.R toy         # a short model fit on synthetic data: about half a minute
Rscript --vanilla run.R preflight   # what the full study needs and what is present: fits nothing
```

In RStudio, set the working directory to this folder and run `source("examples/toy.R")`.

**`check`** compares 437 quantities with `config/published_values.csv`. Of these, 176 are calculated from saved scalar posterior draws, 114 from simulation scores, 69 from interval summaries and 78 by comparison with stored summaries. Fifty-six of the 437 concern the knot-sensitivity fit (F12, Supplementary Section S5.5). Look for fitted rate ratios of 1.30 and 1.17 and 75 changed classifications among 224 points. The check writes `output/check/quick_check.csv` and returns a nonzero exit code on disagreement. It does not refit the study models.

**`toy`** simulates 120 sites with a known interaction and fits the model with the code used for the paper. It prints both rate ratios and the four-corner contrast. `output/toy/toy_references.png` shows the same fit under two reference levels, and `output/toy/toy_results.csv` gives the numbers. The chains are short and the data invented, so the output illustrates the method only.

**`preflight`** checks the required R files, the ten saved inputs of `check` and the benchmark table. It also lists selected prerequisites for the full study. Missing county downloads and optional packages are expected on a first run. A stage marked `present` still requires the remaining steps described in its script.

## Files

| Path | Content |
|---|---|
| `run.R` | Entry point for the three commands |
| `examples/toy.R` | The synthetic example |
| `R/` | Spline bases, interaction, penalties, sampler, support region, diagnostics, GAM and simulation functions |
| `scripts/` | The stages of the full study, numbered in order |
| `config/` | Model settings and seeds, data sources, software versions, reference values |
| `inputs/` | Saved results for `check` and script 13: draws of scalar quantities, summaries at grid points, scores by simulation replicate |
| `results.csv` | For every table and figure: script, output file and what has been verified |

Generated files go to `output/`, county data to `data/`. Git ignores both folders.

## Full study

Run the scripts from this folder in the order shown. None of them starts another, and no script overwrites a fitted model. `results.csv` says which tables each one produces.

1. Download the data described in [`config/data_sources.md`](config/data_sources.md).
2. Install `mgcv` 1.9-3 for the GAMs and `sf` for the maps. The optional script 13 needs `loo` and `posterior`. [`config/software.csv`](config/software.csv) lists the versions used.
3. Run the stages below. Commands for a single chain, segment, task or replicate are examples. Complete every required run for a stage before moving on. The full study requires substantial computing time.

```sh
Rscript --vanilla scripts/01_county_samples.R                        # three county samples
Rscript --vanilla scripts/02_knots_and_support.R national            # also: pilot, expansion
Rscript --vanilla scripts/03_gam_models.R fit pilot
Rscript --vanilla scripts/03_gam_models.R fit national
Rscript --vanilla scripts/03_gam_models.R tables
Rscript --vanilla scripts/04_sampling_variances.R
Rscript --vanilla scripts/05_fit.R national 1                        # EXPENSIVE: one chain; repeat for chain 2 and each fit below
Rscript --vanilla scripts/06_summarise_fit.R national                # repeat for each fit
Rscript --vanilla scripts/07_gam_surface_comparison.R
Rscript --vanilla scripts/08_residual_diagnostics.R
Rscript --vanilla scripts/09_simulation.R design                    # support and knot spacing (Table S8): seconds
Rscript --vanilla scripts/09_simulation.R responses
Rscript --vanilla scripts/09_simulation.R bayes 1                    # EXPENSIVE: tasks 1 to 160
Rscript --vanilla scripts/09_simulation.R gam 1                      # replicates 1 to 20
Rscript --vanilla scripts/09_simulation.R score
Rscript --vanilla scripts/10_figures.R                              # all figures, or for example: 5 S1
Rscript --vanilla scripts/11_quick_check_inputs.R                    # writes rebuilt files to output/inputs/
Rscript --vanilla scripts/12_sampler_validation.R                    # needs no data; about a minute
Rscript --vanilla scripts/13_additional_diagnostics.R pareto         # Table S19(b) Pareto shape; package loo; needs no data
Rscript --vanilla scripts/13_additional_diagnostics.R rank           # Table S28 rank-normalised diagnostics; package posterior; needs no data
Rscript --vanilla scripts/14_estimability.R                          # Table 4: ranks and estimability of the national contrasts; needs the national county sample; seconds
```

Compare the regenerated files in `output/inputs/` with `inputs/` before replacing any saved results.

Script 13 is optional and writes to `output/diagnostics/`. Both modes read the scalar draws saved in `inputs/` and need no county data, so they run without the steps above. Add `draws=chains` to use the saved chains of the fit instead, and `fit=national`, `fit=national_dispensing` or `fit=national_knots10` to `rank` for the three other national fits.

`inputs/national_unequal_precision_draws.csv.gz` holds the seven scalar series of the unequal-precision fit that its original summary saved, rounded to six significant digits. Script 11 does not rebuild this file.

`rank` reports the tail effective sample size as defined in `posterior` up to version 1.7.1, the definition behind Table S28. The column `tail_ess_package` gives the value of the installed version. From version 1.8.0 the two differ where draws tie at the 95% point: for the spatial range of the unequal-precision fit, 3,684 in place of 3,677.

Script 14 is a design calculation from the national county sample. It fits nothing and reads no chain. It gives the ranks of the projection designs and model matrices of the two national models and of the knot-sensitivity fit, and the share r0 of each four-corner contrast vector that lies in the numerical null space of the model matrix, at three singular-value cutoffs (Table 4, Table S35, Sections S4.1 and S5.5). Values of r0 near 10⁻¹⁵ are rounding error and change in the first digit between linear algebra libraries. For the poverty–uninsurance contrasts at the cutoff 10⁻¹⁰ the paper therefore prints the bound "< 10⁻¹⁴", and the script checks bounds, not digits.

The figures are drawn at their printed size in Arial. Add `font=<family>` to use another typeface; a wider one moves some keys. `results.csv` says what was compared with the manuscript figures.

The Bayesian fits ran on a Linux cluster (AMD EPYC 7713, R 4.4.0). All but one used OpenBLAS 0.3.23 on one computing thread. The knot-sensitivity fit `national_knots10` used Intel oneAPI MKL 2023.0.0 on four threads. Each fit has two chains, and the first 4,000 iterations of each chain are discarded.

| Fit | Counties | Iterations per chain | Seeds | Recorded time per chain |
|---|---|---|---|---|
| `pilot_first_run` (F4) | 468 | 40,000 | 1, 2 | 1.0 h |
| `pilot` (F5) | 468 | 60,000 | 3, 4 | 1.6 h |
| `expansion` (F11) | 1,124 | 40,000 | 1, 2 | 6.3 h |
| `national` (F8) | 2,332 | 40,000 | 1, 2 | 30 and 35 h |
| `national_dispensing` (F10) | 2,332 | 60,000 in four segments | 1, 2 | 58 and 54 h |
| `national_unequal_precision` | 2,332 | 40,000 | 1, 2 | 32 h |
| `national_knots10` (F12) | 2,332 | 40,000 | 1, 2 | 26 and 28 h (four threads) |
| Simulation, one of 160 chains | 468 | 40,000 | in `config/simulation.R` | 52 to 70 min |

`national_knots10` is a post hoc sensitivity fit with ten instead of 12 uninsurance knots and otherwise the settings of `national`, which remains the primary analysis. Its library affects rounding and speed only. A refit with another library or thread count samples the same posterior but does not repeat the saved draws digit for digit.

`national_dispensing` takes the segment as a third argument: `scripts/05_fit.R national_dispensing 1 1`, then `1 2`, `1 3` and `1 4`. Each segment continues the previous one exactly. The recorded peak memory was about 3 GB per segment and 4.5 GB for a 40,000-iteration national chain. A saved national chain needs about 0.2 GB on disk. Fitting the GAMs takes about six minutes in total on a desktop computer.

To see that a fit runs on your machine, shorten it and give it a folder of its own:

```sh
Rscript --vanilla scripts/05_fit.R pilot 1 iterations=20 burn=10 out=output/trial
```

## What each result rests on

`results.csv` assigns every table, figure and quoted section to one or more of four kinds of evidence.

| Kind | Needs | Commands |
|---|---|---|
| Recomputed from the compact draws and summaries in `inputs/` | nothing else | `run.R check`; script 13 |
| Recomputed from saved chains or saved GAMs | the chains or models of the fit; the county samples | scripts 06, 07, 08, 10, 11; `03 tables`; `09 score` |
| Design calculations from the county samples | the downloads | scripts 01, 02, 14; `09 design` |
| Complete refit | the downloads and hours to days of computing | script 05; `03 fit`; `09 bayes` and `09 gam` |

No model was refitted to prepare this repository. The chains of every fit, including the knot-sensitivity fit, are the ones summarised in the paper.

## Notation

| Code | Paper |
|---|---|
| `residual_var`, `spatial_var`, `range` | σ², τ², ρ |
| `smooth[, "interaction"]` | τ²ₛ,ᵤᵥ, the interaction smoothing variance |
| pair `c(2, 3)` / `c(1, 2)` | poverty × uninsurance / dispensing × poverty |
| corners `a`, `b`, `c`, `d` | (low, low), (high, low), (low, high), (high, high) |
| `county`, `supported`, `full_grid` | the reference levels of *q*, *g*ₛ and *g*_G |

The four-corner contrast is *q*(a) − *q*(b) − *q*(c) + *q*(d). Its exponential is the ratio of two rate ratios. The paper reports the exponential of the posterior mean contrast (0.902), which differs slightly from the posterior median of the ratio (0.903).

## Data

All sources are public, but this repository contains no county records. CDC WONDER data are subject to [data use restrictions](https://wonder.cdc.gov/mcd-icd10-expanded.html) that each user accepts when querying, so you need to download them yourself. WONDER is updated over time. A later query can return different counts.

## Limitations

- `check` recalculates results from saved draws and scores. It does not refit a model. It compares the estimates of the unequal-precision fit with stored summaries; only script 13 uses the scalar draws of that fit in `inputs/`.
- The fast check uses the existing study fits. Only the toy command fits a model among the three entry points above. `results.csv` records what was recalculated, from which files.
- A refit can differ in the last digits between processors and linear algebra libraries. The knot-sensitivity fit used a different library and thread count from the other fits, as recorded above and in `config/software.csv`.
- The knot-sensitivity fit changes one knot count once. It does not show how the results depend on other knot choices.
- The script for the additional knot search of the expansion was not kept. `scripts/02_knots_and_support.R` checks the chosen knots.
- The first pair screen in July 2026 did not record its software versions, and its spatial GAM for dispensing and poverty was not kept. Both were refitted in November 2026 with the versions listed.
- `results.csv` records the remaining partial coverage.
- The associations are between counties and cannot be read as effects on individuals.

## Citation and licence

Please cite the paper above. The authors have not yet chosen a licence for this code.
