# Treatment leakage in text-based causal inference: replication materials

Code, simulation output, estimates and result tables for

> Adel Daoud, Richard Johansson and Connor T. Jerzak.
> *Detecting and Mitigating Treatment Leakage in Text-Based Causal Inference:
> Distillation and Sensitivity Analysis.* arXiv:2601.02400.
> <https://arxiv.org/abs/2601.02400>

The package belongs to the revised version of the article. Version 1 on arXiv
differs from it in several places; the section "Relation to arXiv version 1" below
lists them.

When text is used to adjust for confounding, the text may also describe the
treatment itself. The article calls this treatment leakage, shows in a simulation
how it biases effect estimates, and proposes text distillation and a sensitivity
analysis to deal with it. The methods are applied to the effect of IMF
labour-market conditionality on child health.

The package has two halves. The simulation is in Python (`python/simulation/`),
with its published output in `data/simulation/`. The application is in R
(`scripts/`), with its estimates and tables in `results/`.

## Known issue in the application (December 2026)

The stored application estimates and tables, and the application results in arXiv v1, come from a damaged copy of `IMFVAC_RD1_20161102.dta` and an earlier version of the code. Two scrambled 8-kilobyte blocks in that copy affect 27 rows for Cuba, Denmark and the Dominican Republic. SHA-256 checksums begin with `c9845dd1a8c6` (intact) or `e9c10a56bba3` (damaged).

The earlier code had two errors. `scripts/2_application_pipeline/01_prepare_tabular.R` attached previous-year covariates by row position; with the damaged copy, almost every country-year received the wrong values. The bootstrap kept each drawn country only once.

Both are now corrected, and `01_prepare_tabular.R` refuses the damaged copy. The files in `results/reference-estimates/` and `results/reference-tables/` are still the old ones, and Tier A reproduces them exactly. They will be replaced after a rerun on the intact file, which changes the estimates. Until then, do not use them as substantive results. The simulation study does not use this file and is unaffected.

## What you can run

| | Needs | Time | Gives |
|---|---|---|---|
| **Tier A** | Only the files in this package | About 2 minutes | The simulation table, the application tables and 12 of the article's 16 data figures, rebuilt from the shipped simulation output and estimates. |
| **Tier B** | The inputs described in `data/restricted/README.md` | About 2 hours on a 40-core machine, plus several days for the optional bootstrap | The application from its inputs: data preparation, propensity models, estimates, diagnostics, all figures. |
| **Simulation** | Python, a GPU for the text generation | 2 minutes for the test; days for all 1,000 batches | The simulation from scratch. See `python/README.md` for what is exactly reproducible and what is not. |

## Tier A: quick start

R with the packages `dplyr`, `tidyr`, `data.table`, `jsonlite`, `ggplot2`,
`patchwork`, `scales` and `glmnet`. From the repository root:

```
Rscript run_tier_A.R
Rscript R/compare_with_reference.R
```

The first command writes tables and figures to `output/`. The second compares
every regenerated table with its shipped counterpart in
`results/reference-tables/`; all ten should be reported as identical. The other 17
reference tables are listed as "not regenerated": they need Tier B.

## Tier B: the application from its inputs

Additional packages: `haven`, `stringr`, `plyr`, `doParallel`, `doRNG`. Put the
inputs in `data/restricted/` (or point `TL_DATA_RESTRICTED` to them), then:

```
Rscript run_tier_B.R
Rscript R/compare_with_reference.R 1e-6
```

`run_tier_B.R` runs the pipeline, the penalty-path consistency check of the stored
point estimates, the diagnostics and then Tier A on the regenerated files. Add
`--bootstrap` to rerun the country-block bootstrap of all 423 text specifications
as well; without it, the figures use the shipped bootstrap draws.

The bootstrap script can also be run on its own. An optional file-name filter (a
regular expression) restricts it to the matching representations, so the 423
representations can be split over several processes or machines:

```
Rscript scripts/2_application_pipeline/06_ipw_text_bootstrap.R "^overlap_16384"
```

The script skips representations whose output already exists, so an interrupted run
can be resumed.

Give every run its own empty output folder (`TL_OUTPUT`). A script that reads
estimates or tables takes the regenerated copy when the output folder holds one and
the shipped copy otherwise, so an output folder left over from an interrupted or
older run would mix results of different runs.

## Where things are

```
run_tier_A.R, run_tier_B.R        entry points
R/paths.R                         all paths and settings in one place
R/diag_helpers.R                  shared functions of the diagnostics
R/compare_with_reference.R        compares output/tables with results/reference-tables

scripts/1_simulation/             simulation table and figure, from data/simulation
scripts/2_application_pipeline/   data preparation and inverse-propensity estimates
scripts/3_application_figures/    estimates to tables and figures
scripts/4_diagnostics/            leakage diagnostics of the appendices
scripts/5_appendix/               numerical counterexample for the identification appendix

python/simulation/                the simulation
python/imf_text/                  how the application's text representations were built

data/simulation/                  published simulation output (1,000 batches)
data/application/                 leakage statistics of the application's representations
data/restricted/                  README only: the inputs that are not shipped
results/reference-estimates/      stored estimates of the application
results/reference-tables/         stored result tables
```

## Which script makes which figure

Figure and table numbers are those of the revised article. Version 1 on arXiv has
seven figures and numbers them differently (its Figures 6 and 7 are the sensitivity
analysis and the sensitivity ranges), and it does not contain the appendix
diagnostics.

| Revised article | Script | Tier |
|---|---|---|
| Figure 3, simulation | `scripts/1_simulation/03_fig_sim_biasvar_article.R` | A |
| Figure 5, estimates and sensitivity ranges | `scripts/3_application_figures/04_fig_panel_estimates_ranges.R` | A |
| Table 3 and Figures 6 and 7, trimming, overlap and balance | `scripts/4_diagnostics/08_overlap_trimming_balance.R` | B |
| Figure 8, term deletion | `scripts/4_diagnostics/04_term_deletion.R` (table), `04b_term_deletion_figure.R` (figure) | B, A |
| Figure 9, leakage detection | `scripts/4_diagnostics/01_leakdetect_decay.R` | A |
| Figure 10, most predictive terms | `scripts/4_diagnostics/03_top_terms.R` | B |
| Figure 11, residual content | `scripts/4_diagnostics/05_residual_content.R` | B |
| Figure 12, placebo injection | `scripts/4_diagnostics/07_placebo_injection.R` (table), `07c_placebo_figure.R` (figure) | B, A |
| Figure 13, leakage injection | `scripts/4_diagnostics/06_injection.R` (table), `06b_injection_figure.R` (figure) | B, A |
| Figures 14 to 19, sensitivity analysis | `scripts/3_application_figures/02_figures.R` | A |

Every script starts with a header that states what it does, what it reads and
what it writes.

## The stored estimates

`results/reference-estimates/` holds the numbers behind the application's
figures, as R data files:

- `tabular/`: for each of the five outcomes, the estimate that adjusts for the
  tabular covariates only, with 1,064 bootstrap draws (`effects.<outcome>.rds`).
  The five files `effects.text.<outcome>.rds` hold an earlier text benchmark with
  1,596 draws; it is tabulated for comparison and not plotted.
- `point/`: for each of the 423 text representations, the five point estimates.
- `bootstrap/`: for each of the 423 text representations, the country-block
  bootstrap draws of the five estimates.

## Settings

All paths are defined in `R/paths.R`. Five environment variables change them:

| Variable | Meaning | Default |
|---|---|---|
| `TL_ROOT` | Repository root | The working directory |
| `TL_DATA_RESTRICTED` | Folder with the inputs that are not shipped | `data/restricted` |
| `TL_OUTPUT` | Where scripts write | `output/` |
| `TL_WORKERS` | Number of parallel R workers | Number of cores minus two |
| `TL_SEED` | Random seed of the application pipeline (`scripts/2_application_pipeline/`) | 42 |

The diagnostics and the appendix script use fixed seeds that are written in each
script, so that they repeat the stored tables; `TL_SEED` does not change them.

The R scripts write only to the output folder. The Python scripts write to the
folder given with `--root`, and the notebook writes to its working directory.

## How closely the results reproduce

- **Tier A is exact.** The tables are computed from the shipped files without any
  random step.
- **Simulation.** The numerical data are exactly reproducible. The text is not,
  because the generated paragraphs of the published run were not archived;
  `python/README.md` explains what a rerun can and cannot match.
- **Application, Tier B.** Data preparation has no random step and reproduces the
  stored intermediate files exactly. The published estimates were computed without a
  random seed, and this matters at one point: the penalty of the propensity model is
  chosen by cross-validation, and a different random split into folds can choose a
  different penalty. The scripts now set a seed, so that new runs repeat, but a new
  run does not return the stored numbers digit for digit.
  `scripts/2_application_pipeline/07_verify_stored_point_estimates.R` is a
  penalty-path consistency check for this case. The candidate penalties do not
  depend on the folds, so the script computes the estimate at every candidate penalty
  and checks that each stored estimate equals one of these values. All 2,120 stored
  point estimates (423 text specifications and the tabular-only benchmark, five
  outcomes each) pass, to within 1e-8. The check shows that the stored numbers follow
  from the inputs and the code. It does not show which penalty the original
  cross-validation selected, and the estimate can differ by several percentage points
  between the candidate penalties.
  After a Tier B run, the tables that are computed from the regenerated point
  estimates therefore differ from the reference tables, and
  `R/compare_with_reference.R` reports them as different.

## Relation to arXiv version 1

The code and the stored results belong to the revised article. Where version 1 on
arXiv says something else, the code is as follows.

- **Estimand and propensity model of the application.** The code computes the
  self-normalised (Hajek) inverse-propensity-weighted estimate of the average
  treatment effect. The propensity model is a ridge-penalised logistic regression
  (`alpha = 0`) with the penalty chosen by five-fold cross-validation, and the
  propensities are predicted in sample.
- **Bootstrap.** Each bootstrap replicate draws countries with replacement and uses
  every drawn country as often as it was drawn, with all its arrangements, as the
  article describes. The code of version 1 and the stored bootstrap draws used every
  drawn country once, so a replicate contained about 63% of the countries and no
  country twice.
- **Identification.** `scripts/5_appendix/identification_counterexample.R` shows
  that two text representations that keep equally much information about the
  confounder need not give the same estimand. The revised article states its
  conditions accordingly.
- **Passage classifier in the simulation.** `para_classification.py` keeps a
  paragraph when its predicted treatment score is below the threshold, so a lower
  threshold removes more text. The labels "Lax", "Moderate" and "Stringent" in
  `tab_simulation.csv` follow the original analysis script, which assigns "Lax" to
  the threshold 0.25 and "Stringent" to 0.75.
- **Vocabulary of the application's text representations.** The notebook selects the
  terms of each vocabulary size with a univariate test against the treatment
  indicator, computed on all documents.

## Software

Tier A needs `dplyr` 1.1 or later, `ggplot2` 3.5 or later and an R build with Cairo
graphics (for the PDF figures). The package was last run with R 4.6.1 (`glmnet` 5.2, `dplyr` 1.2.1, `ggplot2`
4.0.5, `doRNG` 1.8.6.3) and Python 3.12 (see `python/requirements.txt`).

## Licence and citation

The code is released under the GNU General Public License v3.0 (`LICENSE`).
`THIRD_PARTY_NOTICES.md` lists the one piece of third-party code. To cite the
materials, cite the article; `CITATION.cff` has the reference.

Questions: Adel Daoud, AI and Global Development Lab, <https://www.aidevlab.org>.
