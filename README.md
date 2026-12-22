# semirss: semi-parametric location mixtures from ranked set samples

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25546328.svg)](https://doi.org/10.5281/zenodo.25546328)

Code and saved results for the paper

> Seyed Jalaleddin Moniri (2026). *Semi-parametric location mixtures from ranked set samples: what
> the sampling design and the ranks contribute.* Preprint, Research Square.
> <https://doi.org/10.21203/rs.3.rs-11863149/v1>

Ranked set sampling (RSS) is often proposed for estimating finite mixtures when units can be ranked
cheaply. For a two-component location mixture of an unknown symmetric density, the paper asks how
much of the gain from RSS comes from the sampling design and how much from the ranks. This
repository holds the R package written for the study, the scripts that run the simulation study and
produce its tables and figures, and the saved result of every simulation cell.

Author: Seyed Jalaleddin Moniri ([ORCID 0009-0005-2346-9711](https://orcid.org/0009-0005-2346-9711)).

## Contents

| Folder | Contents |
|-|-|
| `semirss/` | R package (base R only): samplers, estimators, Monte Carlo summaries, help pages and tests; `inst/sim/` holds the simulation, summary, analysis, figure and benchmark scripts; `results/full/` the saved per-cell results of the 432-cell study; `results/benchmark/` the comparison with `mixtools::spEMsymloc` |
| `paper/` | The scripts that generate the simulation tables, the number macros and the figures of the paper from the saved results, with their output (`tables/`, `figures/`, `supplement/`) |
| `phase2/evidence/` | Scripts and saved outputs behind Tables 1 and 2 (constant-weight model check, asymptotic benchmark), the numerical checks of the lemma, and the feasibility check reported in Section 7 |

`REPRODUCIBILITY.md` gives the software versions, seeds and commands to rebuild every result.

## Quick start

R 4.1 or later is required. Only base R is used; rerunning the comparison with `mixtools` also
needs that package.

```
cd semirss
Rscript --vanilla tests/run_tests.R
Rscript --vanilla inst/sim/full_summary.R
cd ../paper
Rscript --vanilla make_tables.R
Rscript --vanilla make_figures.R
Rscript --vanilla make_supplement.R
```

These commands run the test suite and rebuild the summary, the tables and the figures from the
saved per-cell results. Rerunning the simulation study itself takes about 84 hours on 20 workers;
see `REPRODUCIBILITY.md`. To install the package, see `semirss/README.md`.

## Not included

* **The text of the paper.** It is available as the preprint cited above.
* **The bone-density data** used in the feasibility check of Section 7: their extraction from the
  public NHANES III files is undocumented, and NHANES data are subject to the NCHS data-use terms.
  The scripts `phase2/evidence/bmd_*.R` therefore cannot be rerun from this repository; their saved
  outputs are included.
* **The code accompanying the original MSc thesis.**

## How to cite

If you use this software or these results, please cite the paper above. Citation metadata are in
`CITATION.cff`.

Every release is archived on Zenodo. To refer to the code itself, use the DOI of the version you
used (version 0.1.0: <https://doi.org/10.5281/zenodo.25546329>) or the DOI that always points to
the latest version (<https://doi.org/10.5281/zenodo.25546328>).

## Licence

MIT (see `LICENSE`).

## Questions

Please open an issue in this repository.
