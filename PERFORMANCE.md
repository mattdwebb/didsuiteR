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
TWFE, did2s, and BJS also reuse prepared arrays during RI. Identical preparation
functions and complete primitive inputs authorize sharing between compatible
backends; their coefficient and native-variance routines remain separate. FLEX
RI retains fresh preparation because mutable designs can change numerical rank
decisions near collinearity.

**CSDID jackknives.** For `fastrcsdid` 1.0.1, RA (`reg`) and DR (`dr` or
`dripw`) with cohort weights and never-treated controls reuse the observed
moments and request the backend's exact `refit` deletion path. The nonlinear
propensity model is re-estimated; no linearized deletion approximation is used.
Keyed surviving ATT cells are returned to the suite's usual support checks.
If a prepared aggregate is unavailable, that deletion uses fresh estimation to
preserve the suite's diagnostic result.

**CSDID RI.** When the installed backend exports `fit_csdid_moments_point`, RI
reuses observed moments and changes every assignment field before evaluation.
Coefficient-only draws omit influence-system and variance construction. Native
draws still re-estimate propensity/outcome models and construct their own VCE.

**LP-DiD.** Prepared genuine-panel inputs cache unit-period lookups, outcome
differences, and covariate lags. Each assignment rebuilds clean controls and
estimation weights. Internal coefficient and deletion calls omit scores/VCE.
Event-study horizon expansion retains fresh estimation because each requested
horizon can have a different scalar support.

**Stacked DiD.** Repeated-cross-section inputs can be compiled to weighted
state-period cross-products. Every call rebuilds cohort stacks, clean controls,
event support, and corrective weights. Near rank boundaries or when an outcome
level dwarfs its variation, the original observation-level QR path is used.
Panel inputs retain that path. Public observed results retain their full stack.

**UN-DID and DID-INT.** State-period means, local comparison slopes, and eligible
local DID-INT slopes are compiled once. The supported aggregate, controls, target
standardization, and weights are still reconstructed. DID-INT pooled and
time-specific slopes are recomputed for deletion samples. If a deleted state
owns an entire period, the time grid and cohort base periods are rebuilt; this
also corrects the standalone backends' former sparse-period jackknife behavior.

## Boundaries and fallbacks

Custom adapters retain independent fresh estimation. CDH caches belong to one
model invocation and are never reused for unrelated outcomes or samples. Other
backend versions, CSDID comparison weights, other CSDID control rules, and
unmapped nuisance methods retain fresh deletion estimation. UN-DID and DID-INT
continue to report unavailable native inference explicitly.

The additional backend APIs are detected by exported capability. Older installed
backends remain supported through their existing transparent paths. Prepared
objects belong to one model invocation; changed samples or options require a
new object. No cached propensity fit is held fixed across assignments.

## Parallel RI and restart

`ri_workers` defaults to one. For built-in adapters, a larger value uses local
R socket workers with one BLAS/OpenMP thread each. Reference assignments are
selected before dispatch and results remain in their original order. Both RI
statistics share each native evaluation, with a point-only fallback when native
variance is unavailable. Custom adapters retain the serial reference path.
One checkpoint block is evaluated at a time, so the supported range is 1 to 25
workers per estimator; larger requests are rejected explicitly.

Set `ri_checkpoint` to a directory to retain immutable blocks of 25 completed
assignments, and `ri_progress=TRUE` to print completed/resumed counts. Checkpoints
are separated by estimator and named specification. Resume requires exact bytes
for the sample, assignments, configuration, and installed suite/backend code.
Changing only the worker count is allowed. `ri_resume=FALSE` starts a new
generation and preserves the old one. Failed draws are retained and never
replaced by new draws.

Completed records use checksummed JSON with exact floating-point encodings; the
identity manifest is byte-compared and never deserialized. A writer lock prevents
concurrent runs from writing the same model directory. If the operating system
terminates R before cleanup, confirm no process still owns that checkpoint,
then remove only its `writer.lock` directory before resuming. Partial temporary
files are ignored; incomplete blocks are recomputed deterministically.

Worker startup can outweigh savings for small jobs. Serial operation remains
the default, and per-worker prepared inputs consume additional memory.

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

The earlier prepared-inference change was measured in a local Windows/R 4.5.3
comparison against the frozen 0.2.0 implementation. It used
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

The next prepared-backend round was measured against the already optimized
preceding implementation, using the same 20-state, eight-period, two-covariate,
19-assignment design and three warmed full-workflow repeats. The larger cases
contain 16,000 observations with genuine panel units for LP-DiD.

| Workflow | Observations | Previous seconds | Updated seconds | Ratio |
|---|---:|---:|---:|---:|
| UN-DID | 1,600 | 0.64 | 0.30 | 2.13 |
| DID-INT | 1,600 | 1.15 | 0.38 | 3.03 |
| LP-DiD | 1,600 | 1.27 | 0.14 | 9.07 |
| Stacked | 1,600 | 0.37 | 0.37 | 1.00 |
| CSDID DR | 1,600 | 1.09 | 1.27 | 0.86 |
| Nine RCS families | 1,600 | 5.03 | 4.70 | 1.07 |
| Stacked | 16,000 | 2.67 | 0.62 | 4.31 |
| LP-DiD | 16,000 | 11.99 | 0.66 | 18.17 |

These timings include preparation, native inference, all original-state
deletions, and both RI methods. They do not imply that every small workload is
faster: nonlinear CSDID was slower in this measurement, and small stacked calls
were unchanged. The R heap high-water mark for the larger stacked case increased
from about 107 to 125 MB; caching can trade memory for time. These are R-managed
heap measurements, not total process memory. All reported numerical outputs,
deletion/support records, and RI hits matched within 2e-10 in all 14 timed cases.

CSDID comparison-weight and not-yet-treated deletion paths need separate
cell-support certification before sharing the batch route. Nonlinear nuisance
estimation remains necessary under each assignment. The prepared backend paths
above reduce repeated work but do not remove this scientific requirement.
