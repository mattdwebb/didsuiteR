# Inference performance

The normal `did_suite()` call reuses work without changing the point estimator,
the reference assignments, or the complete delete-cluster jackknife. No new
options are required.

## Reused calculations

**CDH.** The suite compiles observation counts or weight sums, outcome means, and
covariate means by state and period once per model. Reference assignments change
the cohort vector. Deletions select the surviving states. Every evaluation still
re-estimates the untreated first-difference regression and reconstructs eligible
comparisons, event support, and aggregation weights. Internal coefficient and
deletion evaluations omit score and variance calculations. The public observed
point result and event-study output retain their analytic standard errors.

**The two RI methods.** When both are requested, a successful built-in native
estimate supplies the coefficient and native-studentized statistics. A failed
native estimate triggers a separate point-only evaluation. Thus an unavailable
native variance does not invalidate coefficient RI. Every assignment still gets
its own native variance and nuisance estimates. Inclusive ties, plus-one
p-values, invalid-draw records, and assignment hashes are unchanged. Shared RI
time is recorded once under coefficient RI; total runtime includes all work.

**Linear jackknives.** For the audited 0.1.0 TWFE, did2s, BJS, and FLEX R
backends, the suite prepares observation arrays once and calls the same backend
deletion routine that fresh estimation uses. This retains the original SVD and
fixed-effect calculations. It introduces no new normal-equation approximation.

**CSDID jackknives.** For `fastrcsdid` 1.0.1, RA (`reg`) and DR (`dr` or
`dripw`) with cohort weights and never-treated controls reuse the observed
moments and request the backend's exact `refit` deletion path. The nonlinear
propensity model is re-estimated; no linearized deletion approximation is used.
Keyed surviving ATT cells are returned to the suite's usual support checks.
If a prepared aggregate is unavailable, that deletion uses fresh estimation to
preserve the suite's diagnostic result.

## Boundaries and fallbacks

Custom adapters retain independent fresh estimation. CDH caches belong to one
model invocation and are never reused for unrelated outcomes or samples. Other
backend versions, CSDID comparison weights, other CSDID control rules, and
unmapped nuisance methods retain fresh deletion estimation. UN-DID and DID-INT
continue to report unavailable native inference explicitly.

All input cluster deletions remain required. A surviving aggregate is allowed
to change weights under the changing-support rule; an unidentified deletion is
never silently discarded. The fixed-support option remains available. Standalone
jackknife inference retains Student t with G-1 degrees of freedom. Nonzero
nulls remain supported for native and jackknife inference; R randomization
inference continues to require the zero sharp null.

## Validation

`tests/prepared-inference.R` compares the normal workflow with fresh custom
adapters across all ten families when their optional backends are installed.
It checks point metadata, every deleted estimate and support record, every RI
statistic and hit, native-only failures, weighted unequal state sizes, singleton
cohorts, fixed support, near-collinearity, missing cells, and public event output.
The official CDH numerical fixtures remain part of the unchanged test suite.

Timings depend on sample size, cluster count, requested methods, and the native
backend. The greatest savings occur when CDH would otherwise repeatedly collapse
large individual-level samples. Nonlinear nuisance estimation remains necessary
under every reference assignment.

A local Windows/R 4.5.3 comparison against the frozen 0.2.0 implementation used
1,600 observations, 20 states, eight periods, two covariates, and 19 supplied
reference assignments. Each call included preparation, native inference, all
20 deletions, and both RI methods. The figures below are medians of three warmed
serial runs with one BLAS thread. They are workload examples, not universal speed
guarantees.

| Estimator | 0.2.0 seconds | Updated seconds | Speed ratio |
|---|---:|---:|---:|
| TWFE | 0.33 | 0.18 | 1.83 |
| did2s | 0.36 | 0.19 | 1.89 |
| BJS | 0.38 | 0.23 | 1.65 |
| FLEX | 1.96 | 1.02 | 1.92 |
| CSDID RA | 1.12 | 0.40 | 2.80 |
| CSDID DR | 3.10 | 1.10 | 2.82 |
| UN-DID | 0.67 | 0.61 | 1.10 |
| DID-INT | 1.22 | 1.17 | 1.04 |
| Stacked | 0.70 | 0.36 | 1.94 |
| LP-DiD | 2.40 | 1.23 | 1.95 |
| CDH, three horizons | 2.30 | 0.15 | 15.33 |
| Combined nine RCS families | 12.30 | 5.77 | 2.13 |

The combined call uses CSDID DR. LP-DiD is timed separately with genuine panel
units. UN-DID and DID-INT retain their explicit unavailable-native records and
therefore have little shared-native-RI work to save. Every supported deletion,
reference statistic, hit count, and summary result agreed within 2e-10 with the
fresh reference path in this benchmark.

## Further opportunities

CSDID comparison-weight and not-yet-treated deletion paths need separate
cell-support certification before sharing the batch route. Reusing CSDID
moments for RI offers smaller additional gains because nuisance estimation
still dominates. State-period moments for UN-DID and DID-INT, reusable LP-DiD
outcome differences, and assignment-specific stacked samples remain candidates
for later work. They retain their current numerical paths here.
