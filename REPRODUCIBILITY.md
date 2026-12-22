# Reproducibility and installation guide

This guide rebuilds the simulation results, the tables, the number macros and the figures of the
paper from the files in this repository. All paths are relative to the repository root.

## 1. Software

| Component | Version used | Notes |
|-|-|-|
| R | 4.5.2 (2025-10-31 ucrt), x86_64-w64-mingw32 | Base packages only: `stats`, `parallel`, `utils`, `grDevices`, `graphics` |
| Operating system | Windows 11 x64 (build 26300) | Any platform with R should work; timings below are for this machine |
| Hardware | 24 logical cores; the study used 20 PSOCK workers | |

The R session information for each simulation run is saved in
`semirss/results/full/session_info_*.txt`. No R packages beyond the base distribution are used,
so no lockfile is needed; `renv` was not used.

The commands below assume that `R` and `Rscript` are on the PATH.

## 2. Package

```
cd semirss
Rscript --vanilla tests/run_tests.R          # 39 tests; exits with status 1 on any failure
cd ..
R CMD build --no-build-vignettes semirss
R CMD check semirss_0.1.0.tar.gz              # last result: Status OK (semirss/check/)
R CMD INSTALL semirss_0.1.0.tar.gz            # optional; the scripts below do not need it
```

## 3. Simulation study (about 84 hours on 20 workers)

Run from `semirss/`. Arguments: replicates, workers, output folder, filter.

```
Rscript --vanilla inst/sim/full_study.R 1000 20 results/full "normal,N90,N150"   # incl. sensitivity cells
Rscript --vanilla inst/sim/full_study.R 1000 20 results/full "t5,laplace,N90,N150"
Rscript --vanilla inst/sim/full_study.R 1000 20 results/full "normal,N300"
```

* **Seeds.** Replicate *i* of cell *k* uses `set.seed(20261120 + 10000*k + i)`; the true
  misplacement matrix of cell *k* is computed after `set.seed(999 + k)`. Results therefore do not
  depend on the number of workers or on the order in which cells are run.
* **Grid.** The fixed grid (never reordered; new cells only appended) is written to
  `results/full/full_grid.csv`: 504 main cells defined, of which 420 are run (N = 300 for normal
  components only), plus 12 sensitivity cells.
* **Filter tokens.** Laws (`normal`, `t5`, `laplace`), parts (`main`, `sens`), sizes (`N90`,
  `N150`, `N300`) and explicit cells (`k17`); OR within a type, AND across types. Never run the
  script without a filter: the default runs every cell.
* **Resuming.** Finished cells (one `.rds` per cell with all replicates) are skipped.
* **Compute time** (hours of wall-clock time on 20 workers, summed over cells): normal 6.0
  (N = 90), 10.4 (N = 150), 31.5 (N = 300), sensitivity 1.8; t₅ 6.1 and 10.7; Laplace 6.6 and 11.1.

**Seed check.** On 22 November 2026, five cells were rerun from their seeds into a separate folder
and compared with the committed cell files; see Section 6. The cells were 1 (normal, perfect), 8
(t₅, perfect), 3 (normal, concomitant ρ = 0.9), 6 (normal, constant-weight generation) and 129
(sub-grid cell including the likelihood-type fit).

## 4. Summaries, analysis and working figures

From `semirss/` (minutes):

```
Rscript --vanilla inst/sim/full_summary.R            # -> results/full/full_summary.csv
Rscript --vanilla inst/sim/full_analysis.R           # -> results/full/analysis.md, figures/fig4_n_trend_normal.*
Rscript --vanilla inst/sim/full_figures.R normal     # working figures and tables per law
Rscript --vanilla inst/sim/full_figures.R normal results/full 150
Rscript --vanilla inst/sim/full_figures.R t5 results/full 150
Rscript --vanilla inst/sim/full_figures.R laplace results/full 150
```

## 4a. Benchmark against mixtools (minutes)

Requires `mixtools` (2.0.0.1 was used) and its dependencies, installed from CRAN into the personal library:

```
Rscript -e "install.packages('mixtools', lib = Sys.getenv('R_LIBS_USER'), repos = 'https://cloud.r-project.org')"
```

Then, from `semirss/`:

```
Rscript --vanilla inst/sim/benchmark_mixtools.R AB 20      # Part A (matched settings) and Part B (defaults)
Rscript --vanilla inst/sim/benchmark_summary.R              # -> results/benchmark/benchmark_summary.md, benchmark_partB.csv
```

The data are regenerated with the main study's seeds; the script checks that every replicate's sample SD matches the stored value (largest difference 0).

## 5. Tables, number macros and figures of the paper

From `paper/`:

```
Rscript --vanilla make_tables.R
Rscript --vanilla make_figures.R
Rscript --vanilla make_supplement.R
```

| Script | Output |
|-|-|
| `make_tables.R` | `tables/*.tex` and `tables/numbers.tex` (every simulation number in the text of the paper is a macro) |
| `make_figures.R` | `figures/*.pdf` (fonts embedded) and PNG previews |
| `make_supplement.R` | `supplement/*.tex` (per-cell tables of the supplement) |

Each generated `.tex` file starts with a comment line that gives the generation date, so a rebuild
differs from the committed file in that line and, on systems other than Windows, in its line
endings; nothing else changes in these files. The figures are redrawn, and their `.pdf` and `.png`
files need not come out byte-identical (a PDF file records its creation time).

The LaTeX source of the paper is not part of this repository; the paper is available as a preprint
(see `README.md`).

Tables 1 and 2 of the paper and the numbers in its Section 7 come from saved outputs of the
evidence scripts in `phase2/evidence/` (`alpha_model_check.R`, `rank_information_bound.R`,
`bmd_feasibility.R`, `bmd_provenance.R`, `bmd_population_fit.R`); each script's output is saved
next to it as `*.out`. The three `bmd_*.R` scripts read bone-density data files that are not
distributed with this repository, so they cannot be rerun from it.

## 6. Verification record

On the author's machine (Windows 11, R 4.5.2; 22 November 2026):

| Check | Result |
|-|-|
| Test suite from source | 39 passed, 0 failed (`semirss/tests/last_run.out`) |
| `R CMD check` | Status OK (`semirss/check/R_CMD_check.txt`; tests and examples run; PDF manual built) |
| Seed reproduction (cells 1, 3, 6, 8, 129) | bit-identical to the committed cell files |
| Clean-clone rebuild | all tracked text outputs regenerated byte-identically |

On a second platform, from a fresh clone of this repository (Ubuntu 24.04, R 4.3.3; 22 December
2026; line endings ignored):

| Check | Result |
|-|-|
| Test suite from source | 39 passed, 0 failed |
| `R CMD check --no-manual` | Status OK |
| `full_summary.R` | `full_summary.csv`, rebuilt from the 432 cell files, equals the committed file (2,628 rows) |
| `full_analysis.R`, `full_figures.R` | `analysis.md` and the four `tables_*.md` files equal the committed ones apart from the date line |
| `benchmark_summary.R` | `benchmark_summary.md` equals the committed file apart from the date line; `benchmark_partB.csv` equals it |
| `make_tables.R`, `make_figures.R`, `make_supplement.R` | the 14 generated `.tex` files equal the committed ones apart from the date line |
| `lemma_checks.R`, `alpha_model_check.R`, `bw_model_check.R`, `rank_information_bound.R`, `information_grid.R` | each printed output equals the committed `.out` file; `information_grid.csv` agrees to a relative difference of 1e-13 |
