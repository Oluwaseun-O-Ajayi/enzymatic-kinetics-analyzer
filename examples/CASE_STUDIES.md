# Case studies

Six worked examples that check the package against known answers and against
published measurements. Each runs on data bundled with the repository, on
simulations with a fixed seed, or on a public dataset that
`examples/fetch_public_data.py` downloads, writes its results to
`examples/case_study_results/`, and can be reproduced with one command:

```bash
python examples/case_study_1_parameter_recovery.py
python examples/case_study_2_inhibition_mechanism.py
python examples/case_study_3_interval_coverage.py
python examples/case_study_4_dose_response_warnings.py

python examples/fetch_public_data.py          # needed by cases 5 and 6
python examples/case_study_5_public_inhibition.py
python examples/case_study_6_puromycin.py
```

The numbers below were produced with version 2.1.0. The simulated data sets and
their true parameters are defined in `examples/make_example_data.py`.

| Case | Application | Input |
|---|---|---|
| 1 | Recovering Vmax and Km, with honest intervals | `data/batch_kinetics.csv` (4 enzyme/condition pairs, 8 concentrations) |
| 2 | Identifying an inhibition mechanism | `data/example_inhibition.csv` (simulated competitive inhibition) |
| 3 | Checking interval coverage at small sample sizes | 2,000 simulated experiments |
| 4 | Recognizing dose-response fits that need a second look | `data/batch_ic50_with_reps.csv` (3 compounds, triplicates) |
| 5 | Choosing a mechanism from published measurements | `data/public/vmkmki.csv` (R `nlstools`, 72 rates) |
| 6 | Parameters from published measurements, checked independently | `data/public/puromycin.csv` (R `datasets`, 23 rates) |

## Case 1: Recovering known Michaelis-Menten parameters

**Question.** When the true Vmax and Km are known, how close are the fitted values,
and do the 95% confidence intervals contain the truth?

**Result.** All eight fitted parameters are within 10% of their true values. The
true value lies inside the 95% interval for 7 of 8 parameters. The exception is
Vmax for EnzB/WT (true 0.80, fitted 0.864, interval 0.831 to 0.897). The fits also
separate the wild type from the mutant: Km 10.9 (9.7 to 12.1) against 25.6 (21.9
to 29.3), with non-overlapping intervals.

**What it shows.** A 95% interval is expected to miss about 1 time in 20, so one
miss in eight is consistent with correct intervals. Reporting the miss, rather
than hiding it, is how users learn what an interval promises.

## Case 2: Identifying an inhibition mechanism

**Question.** Given rates at five inhibitor and eight substrate concentrations,
does model comparison choose the mechanism that generated the data?

**Result.** The competitive model has the lowest AICc and an Akaike weight of
0.82. The mixed model follows (delta AICc 3.1, weight 0.18), while the
noncompetitive (delta AICc 194) and uncompetitive (delta AICc 234) models are
ruled out. The competitive fit returns Vmax 12.00, Km
4.04 and Ki 2.59 (95% interval 2.40 to 2.79), against true values of 12, 4 and 2.5.

**What it shows.** The mixed model contains the competitive model as a limiting
case, so it fits almost as well. AICc penalizes its extra parameter, and the
weights express how strongly the data prefer one mechanism over another instead
of declaring a single winner. The mixed fit also carries a warning that alpha
reached its fitting bound, which is the signal to report the competitive fit
rather than the mixed one.

## Case 3: Interval coverage at small sample sizes

**Question.** With six or eight substrate concentrations, how often does a nominal
95% interval for Km contain the true value?

**Result.** Out of 1,000 simulated experiments for each design:

| Points | Student's t (package) | Normal approximation |
|---|---|---|
| 6 | 0.908 | 0.808 |
| 8 | 0.943 | 0.884 |

**What it shows.** Intervals built on the normal distribution are too narrow when
only six to eight points are fitted. The t distribution brings coverage close to
the nominal value at eight points. At six points both fall short, because the fit
is unweighted while the simulated noise grows with the rate; adding concentrations
or weighting the fit is the remedy.

## Case 4: Dose-response fits that need a second look

**Question.** For three compounds measured in triplicate, which IC50 estimates
can be reported as they stand?

**Result.**

| Compound | IC50 (95% CI) | Hill | Note from the package |
|---|---|---|---|
| DrugA | 0.163 (0.102 to 0.262) | 1.73 | fewer than two concentrations on one side of the IC50 |
| DrugB | 0.088 (0.083 to 0.093) | 4.11 | steep Hill slope; check the concentration spacing |
| DrugC | 0.071 (0.062 to 0.081) | 0.90 | plateau extrapolated beyond the data; consider fixing bottom or top |

**What it shows.** Each fit converges and reports a tight-looking interval, yet
each has a design problem that the interval alone does not reveal. The warnings
point to the specific fix: more concentrations around the IC50, finer spacing, or
a fixed plateau.

## Case 5: A mechanism chosen from published inhibition measurements

**Question.** On a dataset measured in another laboratory, which mechanism do the
data support, and which of the fitted models should not be reported at all?

**Input.** The `vmkmki` dataset of the R `nlstools` package, provided by INRA
UMR1233: 72 rates at five nonzero substrate concentrations and six inhibitor
concentrations, in duplicate, plus 12 rows at zero substrate. The source
documentation does not name the enzyme or the units.

**Result.** The 12 zero-substrate rows are excluded, leaving 60 measurements.

| Model | Vmax | Km | Ki | delta AICc | Weight | Warning |
|---|---|---|---|---|---|---|
| uncompetitive | 21.75 | 28.07 | 71.98 | 0.00 | 0.77 | none |
| mixed | 21.75 | 28.06 | 72011 | 2.39 | 0.23 | alpha at its bound; Ki and alpha undetermined |
| noncompetitive | 20.59 | 22.78 | 101.4 | 15.99 | 0.00 | no inhibitor concentration exceeds the fitted Ki |
| competitive | 18.06 | 15.21 | 22.28 | 86.24 | 0.00 | none |

The uncompetitive fit gives Vmax 21.75 (20.74 to 22.76), Km 28.07 (24.40 to 31.74)
and Ki 71.98 (61.43 to 82.53).

**What it shows.** AICc alone would present the mixed model as a close second, at
a delta of 2.4 and a weight of 0.23, which is the range usually read as "the data
do not decide". Its parameters say otherwise: Ki is 72,011 with a standard error
157 times the value, because alpha has been driven to its lower bound and the
model has collapsed towards the uncompetitive one. The warnings catch this, and
the report is the uncompetitive fit. The noncompetitive fit is the control for the
addition made in version 2.1.0: it is a genuine candidate here and it loses on the
evidence, rather than being absent from the comparison.

## Case 6: Michaelis-Menten parameters from published measurements

**Question.** On a classic experimental dataset, do the fitted parameters agree
with an independent fit, and do the intervals separate the two treatments?

**Input.** The `Puromycin` dataset of the R `datasets` package: initial rates for a
Puromycin-treated and an untreated preparation of the same enzyme, at six substrate
concentrations (12 and 11 measurements).

**Result.**

| Treatment | n | Vmax (95% CI) | Km (95% CI) | R-squared |
|---|---|---|---|---|
| treated | 12 | 212.7 (197.2 to 228.2) | 0.0641 (0.0457 to 0.0826) | 0.961 |
| untreated | 11 | 160.3 (145.6 to 174.9) | 0.0477 (0.0301 to 0.0653) | 0.936 |

The same model fitted on the log scale with a different optimiser agrees to within
3 parts in a million, so the agreement is not the same code run twice.

**What it shows.** The treatment raises Vmax, and the intervals for Vmax do not
overlap. The intervals for Km overlap, so these data do not establish a difference
in Km, which is the conclusion a reader should draw from the intervals rather than
from the point estimates of 0.064 and 0.048.
