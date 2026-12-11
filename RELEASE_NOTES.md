# DiD Suite R 0.2.0

This update adds model comparisons and publication output while retaining
each estimator's native target. It does not assume equal ATT weights across
estimators. Existing strict single-call input validation remains available.

## Numerical change: DID-INT common adoption

The integrated common-adoption calculation now follows Eric Jamieson's
`DiDInt.jl` commit `a90db9636e1e55d8f4f4a82d63259035e11015d2`: an all-period
weighted state/year regression, rather than a last-pre-period comparison.
For the no-covariate common-adoption fixture, the ATT changes from
-1.8473486749 to -1.9609142968; the updated jackknife SE is 0.6493608321.
Earlier common-adoption outputs should be regenerated when adopting this rule.

Every input cluster deletion is still required. A surviving ATT remains valid
when its supported weights change. Deleting the only state in a cohort from
an originally staggered sample retains the original staggered aggregation
definition, with supported surviving terms and weights. It does not silently
switch to the common-adoption definition.

## New interface

`specifications=list(...)` compares named models with different covariates,
options or analysis selectors. The result records sample membership and
exclusions. Reference draws are shared only within an estimator family and
identical input-row/assignment structure; independent streams are deterministic
otherwise. Backend comparison restrictions remain estimator specific.

Native and jackknife intervals use their respective reference distributions.
The latter uses all G deletions and t(G-1). RI p-values are not transformed into
confidence intervals. LaTeX and Markdown exports retain unavailable entries.

`event_study=TRUE` retrieves supported CDH, stacked and LP-DiD dynamics, including
pointwise native/jackknife intervals and contributing treated-cluster counts.
The omitted period is explicitly marked. Missing deletion estimates remain
missing rather than being dropped. Diagnostics explain unavailable inference.

## Validation scope

The suite contains frozen official CDH Stata and DID-INT Julia oracles with
explicit source commits and checksums. The blocking workflow compares 422
values. The scheduled latest monitor runs a fresh official CDH R numerical
comparison and reports DID-INT source changes separately. Other estimator families retain their existing suite
regression checks; no new universal upstream certification is implied.
