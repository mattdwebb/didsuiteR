\name{did_suite}
\alias{did_suite}
\alias{discover_estimators}
\alias{assignment_set}
\alias{export_results}
\alias{didsuite_diagnostics}
\alias{plot_events}
\title{Native Difference-in-Differences Comparison Harness}
\description{Discover native R estimators, validate inputs, and isolate estimator
and inference failures. Retains each estimator's supported target and reports
sample comparisons, confidence intervals, diagnostics and dynamic estimates.}
\usage{
did_suite(data, outcome, time, cluster, estimators = "all",
  gvar = NULL, treatment = NULL, assignment_unit = cluster, unit = NULL,
  covariates = character(), weights = NULL, data_mode = "auto",
  inference = "standard", assignments = NULL, reps = 999L, seed = 0L,
  exact = FALSE, null = 0, target_mode = "native", sample_mode = "native",
  event_window = NULL, control_group = "native", estimator_options = list(),
  adapters = list(), specifications = NULL, level = 0.95, event_study = FALSE,
  ri_workers = 1L, ri_checkpoint = NULL, ri_resume = TRUE, ri_progress = FALSE)
discover_estimators()
assignment_set(observed, units = names(observed), reps = 999L, seed = 0L,
  exact = FALSE, supplied = NULL)
export_results(x, path, format = c("csv", "json", "latex", "markdown"), replace = FALSE)
didsuite_diagnostics(x, print = TRUE)
plot_events(x, model = NULL, ci_method = c("native", "jackknife"), file = NULL, ...)
}
\arguments{
\item{data}{Input data frame with complete required variables.}
\item{outcome, time, cluster}{Column names for outcome, time and inference cluster.}
\item{estimators}{Family names or all. cdh selects the built-in CDH dynamic estimator;
dch is an alias. Output uses cdh, and all includes it once.}
\item{gvar, treatment}{Cohort or absorbing binary treatment column; zero cohort means never.}
\item{assignment_unit, unit}{Assignment cluster and optional panel unit columns.}
\item{covariates, weights}{Numeric covariate names and optional positive weight column.}
\item{data_mode}{auto, panel or rcs.}
\item{inference}{point, standard, full, or individual method names.}
\item{assignments, supplied}{Supplied alternative cohort matrix, rows by assignment and columns by sorted units.}
\item{reps, seed, exact}{Bounded alternative count, seed and exact enumeration switch.}
\item{null}{Scalar null. RI currently requires zero.}
\item{target_mode, sample_mode}{Native or explicitly unsupported alternatives; see README.}
\item{event_window}{Two endpoints; supported natively for Stacked, LP-DiD, and the CDH post window starting at zero.}
\item{control_group}{Native by default. Unsupported alternate rules fail.}
\item{estimator_options}{Named per-estimator lists; window and control overrides do not leak. For cdh (or the alias dch), effects is a positive horizon count (default 1), control_group is not_yet or never, and jackknife_support is changing or fixed. Supplying both alias names is a duplicate and fails.}
\item{adapters}{Optional named explicit adapter functions, primarily for contract tests.}
\item{specifications}{Optional uniquely named list of model specifications. Each
contains one estimator, optional covariates, options, weights, and a logical
sample selector of input-row length. This API explicitly uses complete required
rows for each specification and reports exclusions. Legacy calls retain strict
missing-input rejection. Same-family models with identical analysis membership
and assignment histories share deterministic reference assignments. Supply a
named list of matrices to provide assignments to different estimator families.}
\item{level}{Confidence level in (0,1), default 0.95. Native intervals use the
backend's reference degrees of freedom; jackknife intervals use t(G-1).}
\item{event_study}{If true, obtain genuine dynamic output and every cluster
deletion for CDH, stacked DiD, or LP-DiD. Other adapters report unsupported.}
\item{ri_workers}{Worker count from 1 to 25 for deterministic built-in RI, default one. Each worker uses one BLAS/OpenMP thread. Larger requests are rejected.}
\item{ri_checkpoint}{Optional directory for atomic completed RI blocks. Exact sample, assignment, configuration, and software identity are required on resume.}
\item{ri_resume}{Resume the latest matching generation; FALSE starts a new preserved generation.}
\item{ri_progress}{Print completed and resumed assignment counts.}
\item{observed, units}{Observed cohort labels and unique unit labels.}
\item{x}{Harness result.}
\item{path, format}{Explicit output path and CSV, JSON, LaTeX or Markdown format.
LaTeX output uses booktabs and longtable.}
\item{replace}{Allow replacing an existing output file.}
\item{print}{Print diagnostics in addition to returning the structured tables.}
\item{model}{One named model or estimator for the event-study plot.}
\item{ci_method}{Use native or jackknife pointwise event confidence intervals.}
\item{file}{Optional PDF or PNG output path for the plot.}
\item{...}{Additional graphical arguments passed to plot.}
}
\value{did_suite returns summary, method details, event studies and assignments.
discover_estimators returns installed-entrypoint metadata, not certification.
assignment_set returns validated draws, design and SHA256 hash. export_results
invisibly returns the output path. Named models also return sample_comparison,
diagnostics and per-model results in specifications. Event output is in events,
event_status and event_deletions. didsuite_diagnostics invisibly returns summary,
methods and deletion tables. plot_events invisibly returns the plotted rows.}
\details{Jackknife uses all physical cluster deletions with mean centering and
t(G-1). RI recomputes each assigned denominator; invalid draws invalidate its
p-value. Native controls and targets remain estimator specific.
The built-in cdh estimator implements the binary absorbing-treatment average total
effect of did_multiplegt_dyn. It requires equally spaced periods and a complete
group-period grid. Covariates enter an untreated first-difference regression with
period effects. Native analytic inference uses a normal reference. All nuisance
regressions, comparison groups, and weights are re-estimated after reassignment or
deletion. The default changing-support jackknife retains any estimable surviving
aggregate; a missing required deletion invalidates the variance.}
\examples{
discover_estimators()
assignment_set(c(1,1,0,0), letters[1:4], exact=TRUE)
}
