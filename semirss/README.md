# semirss

Semi-parametric estimation of symmetric location mixtures,
g(x) = Σⱼ πⱼ f(x − μⱼ) with f unknown, from simple random samples (SRS) and from balanced ranked
set samples (RSS) with perfect or imperfect ranking. This package accompanies the manuscript
*Semi-parametric location mixtures from ranked set samples: what the sampling design and the ranks
contribute* (S. J. Moniri; preprint: <https://doi.org/10.21203/rs.3.rs-11863149/v1>), and contains
every routine and script used for its simulation study.

**Status.** Version 0.1.0. `R CMD check` passes with status OK (report in `check/`), and the test
suite (39 tests) passes. Licence: MIT (see `LICENSE` and `LICENSE.md`).

## Installation

Requires R ≥ 4.1 and only base packages (`stats`; `parallel` and `utils` for the simulation
scripts). From the folder that contains `semirss/`:

```
R CMD build --no-build-vignettes semirss
R CMD INSTALL semirss_0.1.0.tar.gz
```

The simulation scripts in `inst/sim/` do not need the package to be installed: they source the
files in `R/` directly and are run from this folder (the package root).

## Main functions

| Function | Purpose |
|-|-|
| `fit_semimix()` | One fitting routine for every estimator; see the table below |
| `fit_control()`, `init_values()` | Tolerances, iteration caps and starting values |
| `error_dist()`, `mixture_sd()` | Normal, t₅ and Laplace component laws scaled to a given SD |
| `rmix_srs()`, `rmix_rss()`, `rmix_rss_bw()` | SRS; RSS with concomitant (Dell–Clutter) ranking; RSS with errors generated from the constant-weight misplacement model |
| `dell_clutter_tau()`, `true_alpha()` | Concomitant noise for a target correlation; misplacement matrix implied by concomitant ranking |
| `sym_kde()`, `bandwidth()`, `predict_f()` | Symmetrised kernel estimate of f, its exact integral F, bandwidth rules |
| `alpha_mstep()` | M-step for a doubly stochastic (optionally symmetric) misplacement matrix |
| `rss_loglik()` | Observed-data ranked-set log-likelihood |
| `fit_failed()`, `mc_summary()`, `paired_mse_ratio()` | Failure flag, Monte Carlo summaries, paired MSE ratios |
| `asymptotic_variances()` | Asymptotic benchmark with known component law (manuscript Table 2) |

Every exported function has a help page (`?fit_semimix`, `?samplers`, ...).

## Estimators in the manuscript

| Manuscript label | Call |
|-|-|
| RI-WM | `fit_semimix(x)` |
| RI-L | `fit_semimix(x, rank, H, pi_update = "rank", ml_step = TRUE, alpha = "fixed", alpha0 = matrix(1/H, H, H), control = fit_control(max_iter = 200))` |
| CDA(α̂) | `fit_semimix(x, rank, H, pi_update = "rank")` |
| CDA(I) | `fit_semimix(x, rank, H, pi_update = "rank", alpha = "fixed", alpha0 = diag(H))` |
| P-RI | as RI-L with `f_known = error_dist(law, sigma)` |
| P-RA | as P-RI with `alpha0 =` the true misplacement matrix |
| SRS | `fit_semimix(x_srs)` on an independent SRS |

Switches that change the method (each is a methodological choice, documented in `?fit_semimix`):
`pi_update` (`"srs"` or the rank-aware update with constant nH²), `ml_step`, `alpha`
(estimated or fixed), `algorithm` (deterministic or stochastic), `bandwidth` (`"centred"`,
`"pooled"`, `"formula"`). The manuscript uses the centred bandwidth and the deterministic
algorithm; the pooled rule and the stochastic algorithm appear only in the sensitivity cells.

## Layout

| Path | Contents |
|-|-|
| `R/` | Package code |
| `man/` | Help pages |
| `tests/run_tests.R` | Test suite (base R; runs from source or under `R CMD check`) |
| `inst/sim/full_study.R` | The 432-cell simulation study (seeded, parallel, resumable) |
| `inst/sim/full_summary.R` | Summary of all cells → `results/full/full_summary.csv` |
| `inst/sim/full_analysis.R` | Cross-law tables → `results/full/analysis.md`, N-trend figure |
| `inst/sim/full_figures.R` | Working figures and per-law tables → `results/full/figures/` |
| `inst/sim/benchmark_mixtools.R`, `benchmark_summary.R` | Comparison with `mixtools::spEMsymloc` → `results/benchmark/` |
| `results/full/` | Saved per-cell results (one `.rds` per cell, all replicates) |
| `results/benchmark/` | Saved results of the comparison with `mixtools::spEMsymloc` |
| `check/` | Latest `R CMD check` output, test output and PDF manual |

The full workflow, seeds, timings and the commands that rebuild every table and figure are in
`../REPRODUCIBILITY.md`; changes are listed in `NEWS.md`.
