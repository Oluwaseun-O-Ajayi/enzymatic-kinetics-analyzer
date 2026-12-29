---
title: 'Enzymatic Kinetics Analyzer: Michaelis-Menten, dose-response and inhibition-model fitting with honest uncertainties in Python'
tags:
  - Python
  - enzymology
  - enzyme kinetics
  - dose-response
  - nonlinear regression
authors:
  - name: Oluwaseun O. Ajayi
    orcid: 0000-0003-0040-7217
    affiliation: 1
affiliations:
  - name: Department of Chemistry, University of Georgia, Athens, Georgia, United States
    index: 1
date: 15 October 2026
bibliography: paper.bib
---

# Summary

Enzymes are characterized by how fast they work at different substrate concentrations, and inhibitors by how strongly they slow an enzyme down. These properties are summarized by a few parameters (the maximum rate Vmax, the Michaelis constant Km [@Johnson2011], the half-maximal inhibitory concentration IC50 and the inhibition constant Ki) that are estimated by fitting curves to measured rates. Enzymatic Kinetics Analyzer is a Python package that performs these fits, reports each parameter with a confidence interval, keeps replicate measurements as separate data points, compares competing inhibition mechanisms, and processes many enzymes, conditions or compounds in one call.

# Statement of need

Kinetic data sets are small, typically six to twelve concentrations, and small data sets make uncertainty easy to misstate. Intervals computed from the normal distribution are too narrow at these sample sizes, averaging replicates before fitting discards information and degrees of freedom, and an IC50 interval that is symmetric on a linear scale can include negative concentrations. These problems are common in spreadsheets and one-off scripts. The package is intended for biochemists and students who analyze kinetic and dose-response data in Python and want results whose uncertainties are computed correctly and whose limitations are stated, together with a test suite that checks those properties.

# State of the field

Commercial curve-fitting packages are widely used in biochemistry but are not scriptable in open pipelines. In R, the drc package [@Ritz2015] provides a comprehensive framework for dose-response models and renz [@Aledo2022] covers enzyme kinetic analysis, including linearized and nonlinear Michaelis-Menten fitting. In Python, SciPy [@Virtanen2020] supplies the nonlinear least-squares engine but no kinetic models, interval conventions or laboratory data readers.

Enzymatic Kinetics Analyzer was built as a Python package rather than as a contribution to these R packages so that kinetic analysis can sit in the same environment as the Python tools increasingly used for laboratory automation, instrument data processing and machine learning. It deliberately covers a narrow set of models with careful defaults instead of the breadth of drc.

# Software design

The package separates models (`models`), fitting (`fitting`), input conversion (`io`), batch processing (`batch`) and output (`plotting`, `report`). Every fit returns a `FitResult` with parameters, standard errors from the scaled covariance matrix, Student's t confidence intervals with n - p degrees of freedom, the residual sum of squares, R-squared and the small-sample Akaike information criterion (AICc) [@Hurvich1989].

Three design choices address the problems above. Replicates are fitted as individual points, and the readers convert common spreadsheet layouts to a long format that makes this the default. The four-parameter logistic model is fitted on log10(IC50), so the IC50 interval is symmetric on the logarithmic scale and never includes zero; the plateaus can be fixed, for example at 0 and 100 for percent activity. Competitive, uncompetitive, noncompetitive and mixed inhibition are fitted globally to all substrate and inhibitor concentrations and ranked by AICc with Akaike weights, so that the evidence for a mechanism is reported rather than assumed. Because a global fit converges and prints a number for every parameter even when the experiment cannot determine it, each inhibition fit also carries warnings: a parameter driven to its fitting bound, a standard error larger than half the value, an interval reaching zero, fewer than three nonzero inhibitor concentrations, or a constant larger than every tested concentration. Rows with zero substrate, where every model predicts exactly zero, are excluded by default so that they do not narrow the intervals. Batch dose-response fits add plain-language warnings when an IC50 lies outside the tested range, when fewer than two concentrations lie on one side of it, or when a plateau is extrapolated beyond the data.

The intervals are asymptotic and can still be too narrow when an experiment does not constrain a parameter, for example Km when no substrate concentration exceeds it; the documentation states this. Integrated rate equations and progress-curve fitting are outside the current scope.

![(a) Global fit of the competitive-inhibition model to the simulated example data set (true Ki = 2.5). (b) Coverage of nominal 95% confidence intervals for Km in 1,000 simulated experiments per design, using the normal distribution as in version 1 of the package or Student's t distribution as in version 2. The figure is regenerated by `paper/make_figure.py`.\label{fig:coverage}](figure.png)

The test suite checks exact parameter recovery from noise-free data, the t-based interval construction, the coverage of Km intervals in repeated simulated experiments (\autoref{fig:coverage}), the use of replicates in the fit, the log-scale symmetry of IC50 intervals, fixed plateaus, identification of each simulated inhibition mechanism, the exclusion of zero-substrate rows, the warnings raised by collapsed fits and uninformative designs, the data readers, and that all examples run. Continuous integration runs the tests on Linux, macOS and Windows.

# Research impact statement

The package gives laboratories and courses a tested, open Python route from raw rates to kinetic parameters with correctly sized uncertainties, and makes the choice between inhibition mechanisms explicit. \autoref{fig:coverage}b shows why this matters at typical sample sizes: with six to eight substrate concentrations, normal-distribution intervals covered the true Km in fewer than 90% of simulated experiments, against a nominal 95%. Six reproducible case studies (`examples/CASE_STUDIES.md`) check parameter recovery, mechanism identification, interval coverage and dose-response diagnostics against known answers, and reproduce kinetic parameters and a mechanism from two published datasets.

# AI usage disclosure

The author designed and wrote the original version of this software in December 2025, and wrote this paper. In October 2026, Claude Opus 5.5 (Anthropic) was used for code review, refactoring, and testing. The author directed and verified all changes and takes full responsibility for the work.

# Acknowledgements

This work was conducted independently and received no specific funding from any agency in the public, commercial, or not-for-profit sectors.

# References
