# Changelog

All changes to the `semirss` package and to the study scripts, with the date and the nature of
each change. "Engineering" changes do not alter any numerical result; "method" changes do, and
each is a documented decision or correction.

## 0.1.0 (22 November 2026)

**Public repository (22 December 2026)**
- Documentation only: README, NEWS and the header comments of the scripts were updated for the
  public repository, and references to files that are not part of it were removed. One of them
  was in the header line that `inst/sim/benchmark_summary.R` writes, so that line changed in the
  script and in the saved `results/benchmark/benchmark_summary.md`. No numerical result changed.
- Released as version 0.1.0 on GitHub (tag `v0.1.0`) and archived on Zenodo
  (<https://doi.org/10.5281/zenodo.25546329>).

**Licence (22 November 2026)**
- MIT. `DESCRIPTION`: `License: MIT + file LICENSE`; `LICENSE` holds the year and copyright holder; `LICENSE.md` holds the full text (excluded from the built package). No code or numerical result changed. `R CMD check`: Status OK; 39 of 39 tests pass.

**Benchmark (22 November 2026)**
- `inst/sim/benchmark_mixtools.R`: RI-WM against `mixtools::spEMsymloc` (mixtools 2.0.0.1, CRAN), on the data of the main study (same seeds). Part A, matched settings: agreement to within 1e-8 in all non-merged replicates. Part B, `spEMsymloc` defaults on the 36 sub-grid cells.
- `inst/sim/benchmark_summary.R`: writes `results/benchmark/benchmark_summary.md` and `benchmark_partB.csv`.

**Engineering**
- Help pages for all 19 exported functions (`man/`); package help page.
- `DESCRIPTION`: author and maintainer, description; `utils` moved from Imports to Suggests
  (used only by the simulation scripts).
- `NAMESPACE`: `rmix_rss_bw()` and `asymptotic_variances()` exported.
- `alpha_mstep()`: local helper renamed (`resid2`) in the non-symmetric branch. The study only
  uses the symmetric branch, so this rename cannot affect its results; the non-symmetric branch is
  covered by the test suite, which still passes.
- `tests/run_tests.R`: runs from the source folder or, under `R CMD check`, from the installed
  namespace. `R CMD check`: status OK.
- `.Rbuildignore` for results and logs.
- `inst/sim/full_summary.R`: failures split by cause (error, numerical, iteration cap, merged
  locations, proportion below 1/N); count of replicates with estimates; secondary paired ratio on
  replicates where neither fit failed.
- `inst/sim/full_analysis.R`: cross-law analysis (all and both-ok ratios, matched cells), trend
  in N, sensitivity cells and compute time; writes `results/full/analysis.md`.
- `inst/sim/full_figures.R`: working figures and tables per law; optional maximum N.

## 0.0.1 (18–21 November 2026): full simulation study

**Method (18 November 2026)**
- `inst/sim/full_study.R`: 420 main cells (3 laws × N = 90, 150; normal also at N = 300) and
  12 sensitivity cells, 1,000 replicates each; methods RI-WM, CDA(α̂), CDA(I), P-RI, P-RA, SRS,
  and RI-L on a 36-cell sub-grid. Seed of replicate i of cell k: 20261120 + 10⁴k + i.
- `rmix_rss_bw()`: RSS generated from the constant-weight misplacement model (tested).
- `fit_control(alpha_inner =)`: number of α M-steps per outer iteration (default unchanged:
  one for the rank-aware algorithm, 500 with the likelihood step).

## 0.0.0 (17–18 November 2026): re-implementation and pilots

**Method (corrections relative to the thesis code, each a documented decision)**
- Rank-aware mixing-proportion update with normalising constant nH² (the thesis prints nH³).
- F estimated by the exact integral of the symmetrised kernel estimate (a proper distribution
  function), not by a running sum of density values.
- Bandwidth: Silverman's rule on the weighted, symmetrised centred residuals ("centred");
  the thesis code's rule on the pooled data ("pooled") and the thesis text's formula are kept as
  options.
- Deterministic algorithm run to convergence (primary); the thesis's stochastic algorithm kept
  as an option, with averaging after burn-in.
- Failed fits are counted and reported, never dropped or replaced.
- Dell–Clutter noise scaled by the standard deviation of the mixture (as the thesis text
  describes); scaling by the component SD (as the thesis code did) kept as an option.

**Engineering**
- New package written from scratch; the original thesis code is not part of this repository.
- Base-R test suite; regression of the SRS routine against the thesis routine (the regression
  script needs the thesis code and is not part of this repository).
- Pilot studies (not part of this repository) and evidence scripts (`../phase2/evidence/`).
