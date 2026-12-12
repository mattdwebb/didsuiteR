# DiD Suite for R

**Compare difference-in-differences estimates and their uncertainty in one table.**

Suppose schools adopt a policy in different years. You want to see how the
estimated effect and standard error change when you use TWFE, two-stage DiD,
imputation, or another supported estimator. `did_suite()` calls the installed
R implementations with a common set of input names and returns a table you can
inspect or export. It keeps each estimator's own definition of the effect and
reports unavailable methods explicitly.

## Install and run a first comparison

Use R 4.1 or later. Install the three estimators used in the first example and
the suite; `remotes` installs its public R dependencies:

```r
install.packages("remotes")  # once, if needed
remotes::install_github(c("mattdwebb/fasttwfeR", "mattdwebb/fastdid2sR",
                          "mattdwebb/fastbjsR", "mattdwebb/didsuiteR"))
```

To install from downloaded source directories instead, run `R CMD INSTALL` on each estimator
and then on `didsuiteR`; the suite needs `digest` and `jsonlite`. R runs the
estimators directly and does not require Python or Stata.

The included teaching data contain 960 pupil observations in 12 schools over
2010–2017. Four schools adopt in 2013, four in 2015, and four never adopt.
`test_score` is measured in score points and `baseline_score` is a predetermined
covariate. These are fictional repeated cross sections, not a panel of pupils.
The artificial policy effect is two points; sampling disturbances make the fitted
estimates differ from that value. [Variable definitions and generation code](inst/extdata/DATA_GUIDE.md)
are included.

```r
library(didsuiteR)
school_data <- read.csv(system.file("extdata", "school_policy.csv",
                                    package = "didsuiteR"))
comparison <- did_suite(school_data, "test_score", "year", "school",
                        gvar = "first_treat", covariates = "baseline_score",
                        data_mode = "rcs", estimators = c("twfe", "did2s", "bjs"),
                        inference = "standard")
example_result <- comparison$summary[c("estimator", "estimate", "native_se",
                                      "jackknife_se", "jackknife_p", "status")]
print(example_result, digits = 7, row.names = FALSE)
```

Actual output, rounded to six decimal places:

| Estimator | Estimate | Native SE | Jackknife SE | Jackknife p-value | Status |
| --- | --- | --- | --- | --- | --- |
| twfe | 2.012599 | 0.367339 | 0.401294 | 0.000393 | PASS |
| did2s | 2.316869 | 0.285375 | 0.336814 | 0.000027 | PASS |
| bjs | 2.316869 | 0.290170 | 0.336814 | 0.000027 | PASS |

TWFE estimates an adjusted difference of about **2.01 score points**, compared
with **2.32 points** for two-stage DiD and imputation. The last two estimates
coincide here because they use the same untreated model and static aggregate;
their native standard errors differ. `jackknife_se` deletes schools one at a time.
Its p-value uses Student t(11), reflecting the 12 schools, not the 960 pupil rows.
`PASS` means the requested computations succeeded, not that the causal assumptions
have been established. Save the complete comparison with:

```r
export_results(comparison, "school_comparison.csv")
```

## Add estimators

Install only the packages you need. `discover_estimators()` shows which are
available in your R library.

| Suite name | R package / repository | Important scope |
|---|---|---|
| `twfe` | `fasttwfeR` | Pooled fixed-effect coefficient |
| `did2s` | `fastdid2sR` | Untreated first stage, static aggregate |
| `bjs` | `fastbjsR` | Untreated-outcome imputation |
| `flex` | `fastflexR` | School/state-group flexible effects |
| `csdid` | `fastrcsdid` | Repeated cross sections; none, RA, IPW or DR |
| `undid` | `suiteundidR` from `suiteundidR` | Suite adapter; no separate native analytic SE |
| `didint` | `suitedidintR` from `suitedidintR` | Covariate standardization; no separate native analytic SE |
| `stacked` | `faststackedR` | Explicit event window containing −1 |
| `lpdid` | `fastlpdidR` | Genuine panel and explicit pooled window |
| `cdh` | Built into `didsuiteR` | CDH dynamic DiD; binary absorbing treatment, complete group-period grid |

### CDH dynamic DiD

The built-in `cdh` estimator follows `did_multiplegt_dyn` for binary absorbing
treatment. It needs no additional estimator installation:

```r
cdh <- did_suite(school_data, "test_score", "year", "school",
                gvar = "first_treat", covariates = "baseline_score",
                estimators = "cdh", inference = "standard",
                estimator_options = list(cdh = list(effects = 2)))
print(cdh)
```

`dch` is an accepted alias in both `estimators` and `estimator_options`.
Results use the canonical name `cdh`, and `estimators="all"` includes it once.
Run `source(system.file("examples", "cdh.R", package="didsuiteR"))` for a
standalone example with native and jackknife standard errors and p-values.

`effects = 2` includes the adoption period and the following period; the
default is one effect. The scalar is CDH's average total effect, weighted by
treated group-period sample mass. Not-yet-treated controls are the default;
set `control_group = "never"` in the CDH options for never-treated controls.
The suite supports native analytic inference, complete cluster jackknives,
coefficient RI, and native-studentized RI. [Definitions, limits, and validation](CDH.md).

Repositories are under [mattdwebb](https://github.com/mattdwebb).
The UN-DID adapter installs as `suiteundidR`, separately from the original CRAN `undidR` package. CSDID uses the canonical `fastrcsdid` package from the `R` subdirectory of `mattdwebb/fastcsdid`.

For stacked DiD, for example, use `estimators = c("twfe", "stacked")` and
`estimator_options = list(stacked = list(event_window = c(-1, 1)))` in the call
above after installing `faststackedR`. For LP-DiD load the included
`school_panel.csv`, pass `unit = "school", data_mode = "panel"`, select
`estimators = "lpdid"`, and set `event_window = c(0, 1)`. That file tracks the
same schools over time; pupil row numbers must not be invented as panel IDs.

`estimators = "all"` asks for every adapter. It cannot make LP-DiD support
repeated cross sections or make CSDID use panel equations. Expect an explicit
`UNSUPPORTED` row when a package or requested feature is unavailable.

## Choose covariates and inference

Omit `covariates` for no additional controls. Otherwise supply names of numeric
columns, as above. Unsupported covariate requests fail rather than being ignored.
Never-treated cohorts are zero in the common interface; the suite translates
that convention when a standalone estimator uses a different one.

Every jackknife requires an estimate for each input cluster deletion. When one
cohort disappears, an estimable surviving aggregate is reweighted and retained.
An undefined deletion invalidates that inference method; it does not erase an
otherwise valid original point estimate. CSDID additionally permits an explicit
fixed-support policy through its estimator options.

An unavailable native standard error is reported as missing, not replaced with a
jackknife standard error under a native label. Inspect `comparison$details` and
the status/failure columns when a row is partial. In observational work,
randomization inference still needs a defensible reference assignment mechanism.

## Interpret comparisons carefully

Different estimators can weight cohorts and periods differently. A common input
table does not ensure a common ATT under heterogeneous effects. The suite keeps
those native targets and labels them; automatic common-sample intersections and
general harmonized targets are not implemented. Legacy calls reject missing
required inputs. The named-specification interface below explicitly selects
complete required rows and reports every resulting sample difference.

Use `?did_suite`, `?assignment_set`, and `?export_results` for the API. The
[method specification](METHOD_SPECIFICATION.md), [inference guide](INFERENCE.md),
and [validation record](VALIDATION.md) describe the supported calculations.
[Developer details](docs/DEVELOPER_REFERENCE.md) are separate from this walkthrough.
Cite the estimators used and record package versions and source commits.
The wrapper's original code is [MIT licensed](LICENSE); estimator licenses remain
separate.

After installation, `Rscript tests/readme.R` checks the worked comparison when
its three optional estimator packages are installed. The [executable example](inst/examples/school_policy.R)
and its expected numerical results ship with the package. Release integration
checks install all supported dependencies; a wrapper-only CI run does not certify
every optional estimator.

Current candidate checks: [release validation](RELEASE_VALIDATION.md).

### CSDID dependency

Install the canonical public CSDID package with
`remotes::install_github("mattdwebb/fastcsdid", ref = "78312e22c7e13a99d7cee7d7d0f4f0668667d88b", subdir = "R")`.
This reviewed source commit adds the optional point-only moment API after the
immutable v1.0.1 release. It is not a new tagged release; older backends retain
the transparent fallback paths.
The separate research repository named `fastrcsdid` is not a suite dependency.


## Inference scope and deletion support

The suite provides coefficient RI (`ri_beta`) and native-studentized RI
(`ri_t_native`) in addition to native and standalone jackknife inference.
These tests are implemented by the suite. Standalone Fast CSDID intentionally
has a narrower public inference API, so its API checker rejects those option
names; that restriction does not remove the suite's separately tested methods.
See [jackknife support and identification](JACKKNIFE_SUPPORT.md) for surviving
ATT aggregation, full-sample failures, overlap limits, and interface differences.

## Compare named specifications

Name each model so that different versions of one estimator remain distinct.
For example, after installing Fast CSDID, compare regression adjustment and
doubly robust inverse-probability weighting on the same school sample:

```r
models <- did_suite(school_data, "test_score", "year", "school",
  gvar = "first_treat", data_mode = "rcs", inference = "full", reps = 99,
  seed = 2026,
  specifications = list(
    RA = list(estimator = "csdid", covariates = "baseline_score",
              options = list(method = "reg")),
    DRIPW = list(estimator = "csdid", covariates = "baseline_score",
                 options = list(method = "dripw"))))
print(models)               # compact table
print(models, full = TRUE)  # method-specific SEs, intervals and p-values
models$sample_comparison
didsuite_diagnostics(models)
export_results(models, "models.tex", "latex")
export_results(models, "models.md", "markdown")
```

Each model can also supply `sample`, a logical vector with one element per
input row, and a weight-column name. The suite then retains complete required
rows for that declared model. It records original row indices, counts and
overlap in `models$input$analysis_rows` and `models$sample_comparison`; exclusions
are not hidden. This describes the analysis input, not every backend's internal
control eligibility, overlap restriction or aggregation support.

Same-family models share RI draws when analysis rows and cluster/cohort/time
histories match. This includes RA and DRIPW on the same input sample. Otherwise
the suite records the difference and uses deterministic independent streams.
The comparison does not force equal native ATT targets. For exact comparisons
across languages, supply the same explicit assignment matrix; independently
generated language-specific seeded streams need not be identical. Across
different families or samples, provide a named list of assignment matrices,
one per model. Every matrix is still checked against its model's design.

Native confidence intervals use the estimator's normal or t reference.
Standalone jackknife intervals use t(G-1) and all G deletion estimates. The
default level is 95%; set `level = .90` for 90%. RI output consists of p-values,
not inverted confidence sets. Unavailable entries remain `N/A`. LaTeX export
uses `booktabs` and `longtable`; overwrite requires `replace = TRUE`.

## Diagnostics and event studies

`didsuite_diagnostics()` returns sample counts, method statuses and every
attempted deletion. Detailed codes are `0 PASS`, `1 NOT_REQUESTED`,
`2 NATIVE_UNAVAILABLE`, `3 UNSUPPORTED`, `4 IDENTIFICATION_FAILURE`, and
`5 NUMERICAL_FAILURE`. The existing overall PASS/PARTIAL statuses remain.
Known absent native variance formulas differ from numerical failures. Deletion
records identify disappearing cohorts and changed keyed aggregate terms where
the backend exposes them. An estimable surviving ATT is retained even when
its weights change; any undefined required deletion invalidates the jackknife.

For genuine supported dynamics, request `event_study = TRUE` with CDH,
stacked DiD or LP-DiD and the relevant horizon options. For example:

```r
dynamic <- did_suite(school_data, "test_score", "year", "school",
  gvar = "first_treat", estimators = "cdh", event_study = TRUE,
  estimator_options = list(cdh = list(effects = 2)))
dynamic$events
plot_events(dynamic, ci_method = "jackknife", file = "cdh_events.pdf")
```

The event table retains native and jackknife SEs, degrees of freedom, pointwise
intervals, and contributing treated-cluster counts. The full deletion matrix
is saved in `$event_deletions`. Reference period -1 is marked when present;
the LP-DiD reference count is unavailable because it has no independently
estimated coefficient. A missing required deletion leaves that horizon's
jackknife interval unavailable. Other adapters return an explicit unsupported
event status; scalar estimates are never relabeled as dynamic effects.

See [release notes](RELEASE_NOTES.md) for the DID-INT common-adoption numerical
change and [upstream checks](docs/UPSTREAM_COMPATIBILITY.md) for the pinned
blocking numerical gate and nonblocking latest-CDH numerical/source-drift monitor.

### Longer randomization runs

Built-in estimators can share prepared data and evaluate predetermined RI
assignments on local workers. Serial execution remains the default.

```r
randomized <- did_suite(school_data, "test_score", "year", "school",
  gvar = "first_treat", estimators = "cdh",
  inference = c("ri_beta", "ri_t_native"), reps = 999, seed = 42,
  estimator_options = list(cdh = list(effects = 2)),
  ri_workers = 2, ri_checkpoint = "ri-checkpoints", ri_progress = TRUE)
```

Repeat the call to resume completed assignments. The sample, assignments,
options, and installed estimator code must match exactly; changing the worker
count is allowed. `ri_resume = FALSE` starts a new generation while preserving
the old one. Failed draws remain in the record and invalidate the affected
RI p-value. See [performance and restart details](PERFORMANCE.md), including
numerical fallbacks and recovery from an interrupted checkpoint writer.
