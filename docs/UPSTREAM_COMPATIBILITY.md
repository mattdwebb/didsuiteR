# Upstream compatibility checks

The required `pinned-upstream` job executes this R suite against 422 numerical
values from frozen official CDH Stata and DID-INT Julia runs. Each fixture has
an upstream commit, scope, and SHA256 manifest. A changed fixture, missing
DID-INT backend, missing numerical row, or exceeded tolerance fails the job.
The artifact reports every expected value, actual value, gap, and tolerance.

CDH covers common and staggered binary absorbing adoption, one to three
horizons, covariate adjustment, native SEs, every physical deletion, and
jackknife SEs. DID-INT covers common, sparse common, and surviving-cohort
deletions under the upstream integrated definition. Additional suite tests
cover weighted CDH, shared random assignments, and the other adapters. These
are distinct from a claim of newly established official parity for all ten
estimator families.

Run `Rscript tools/upstream_compatibility.R output_directory` from the source
root after installing the suite and the DID-INT commit in `estimator-lock.json`.
No test is skipped when the required backend is missing.

The scheduled/manual latest-upstream workflow is nonblocking. It fetches the
current upstream SHAs and reports `CHANGED`, `UNCHANGED`, or `FETCH_FAILED`.
For CDH it then installs the exact fetched official R revision, executes 162
full/deletion estimates, and compares 342 estimates, native SEs and jackknife
SEs against the suite. The current oracle and numerical differences are saved
as artifacts. Upstream errors or mismatches are failures in this nonblocking
monitor, not passing parity results.

The DID-INT latest check remains source-only and labels latest numerical
validation `NOT_RUN`; it does not execute Julia. Frozen Julia parity remains
covered by the pinned numerical gate. If upstream changes, regenerate its
oracle in an isolated environment, inspect the differences, and deliberately
update the pin. Never replace a fixture merely to make a failing comparison pass.

For local machines without a compiler, the official generator accepts an
optional third argument naming the official package source directory. It
sources those unmodified R functions and explicitly selects the upstream
non-Rcpp path. The output records that engine, distinguishing it from a package
installation. The hosted workflow compiles and installs the package normally.
