# Changelog

## 2.1.0 (2026-12)

### Added
- Pure noncompetitive inhibition (`noncompetitive`) as a three-parameter model of its own, and in the default set compared by `compare_inhibition_models`. Previously it could only be reached as the alpha = 1 case of the mixed model, so a noncompetitive mechanism was never offered as a candidate.
- Warnings for inhibition fits (`inhibition_warnings`, and the `notes` field of every `FitResult`): a parameter driven to its fitting bound, a parameter whose standard error is more than half its value or whose interval reaches zero, fewer than three nonzero inhibitor concentrations, and a fitted Km or Ki above every tested concentration. `compare_inhibition_models` returns them in a `note` column.
- Case study 5, the choice of a mechanism from published inhibition measurements, and case study 6, Michaelis-Menten parameters from the Puromycin dataset checked against an independent fit.
- `examples/fetch_public_data.py`, which downloads the two public datasets used by those case studies. They are fetched rather than bundled because they belong to GPL-licensed R packages.

### Changed
- `fit_inhibition` and `compare_inhibition_models` exclude rows with zero substrate by default (`drop_zero_substrate=False` keeps them). Every model predicts exactly zero there, so such rows add no information about the parameters while still counting towards the degrees of freedom, which makes the residual variance, the confidence intervals and AICc too small.

## 2.0.1 (2026-10)

### Changed
- Paper: wording and metadata corrections.

## 2.0.0 (2026-10)

Version 2 replaces the script collection of version 1 with an installable package, `enzyme_kinetics`. The scripts in the repository root and the `src/` folder were removed; their tasks are covered by `examples/`.

### Fixed
- `run_analysis.py` failed on the bundled data (it expected a column named `substrate_concentration_uM`).
- `run_ic50_analysis_with_reps.py` failed (it passed fitted parameters back into the fitting function as data) and averaged across concentrations rather than replicates.
- `generate_pdf_report.py` required `fpdf`, which was not listed as a dependency; reports are now built with Matplotlib.
- Confidence intervals used z = 1.96 regardless of the requested level and sample size. They now use Student's t distribution with n - p degrees of freedom; in simulated eight-point experiments the coverage of nominal 95% intervals for Km rose from about 0.89 to about 0.94.
- Two Michaelis-Menten fitters and two inconsistent IC50 models (one with the Hill slope fixed at 1, one bounded to 0 to 100) were merged into one implementation each.
- The bundled batch kinetics file had one to three points per group; it now holds simulated data with eight substrate concentrations per group and known parameters.

### Added
- IC50 fitted on the log scale with an asymmetric interval; optional fixed bottom and top.
- Replicates fitted as individual points; readers for replicate and compound tables.
- Competitive, uncompetitive and mixed inhibition models with global fitting and AICc model comparison.
- Warnings for dose-response fits that extrapolate plateaus, place the IC50 outside the tested range or have too few concentrations on one side of it.
- Tests, including a simulation check of interval coverage, and continuous integration on Linux, macOS and Windows; `CONTRIBUTING.md` and this changelog.

## 1.0.0 (2026-07)
- Initial archived release.
