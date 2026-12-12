# Changelog

## Unreleased

- Reuse immutable sample preparation for exact assignment and cluster-deletion
  evaluations; retain assignment-specific support, weights, and nuisance updates.
- Add prepared-input regressions against fresh estimation, including every
  deletion and numerical or sparse-support edge cases. See PERFORMANCE.md.
- Add deterministic RI workers, progress, and exact-identity checkpoint/restart.


## Unreleased

- Reuse immutable CDH state-period summaries across reference assignments and
  cluster deletions. Recompute treatment-dependent nuisance regressions,
  eligible controls, support, and weights for each estimate. Internal point-only
  evaluations omit analytic variance work; public point and event output retain it.
- Evaluate coefficient and native-studentized RI together for built-in adapters,
  retaining coefficient RI when native inference is unavailable or fails.
- Use audited exact prepared deletion paths for supported linear backends and
  CSDID RA/DR cohort-weighted estimates with never-treated controls. Retain all
  deletion estimates, changed-support diagnostics, and explicit failures.
- Add parity regressions covering weighting, singleton cohorts, conditioning,
  nonzero-null handling, events, and native-only failures. See [PERFORMANCE.md](PERFORMANCE.md).

## 0.2.0

- Add CDH (`cdh`, alias `dch`) for binary absorbing treatment, including native
  inference, complete deletion jackknives, and the suite's two RI procedures.
- Change DID-INT common adoption to the upstream integrated all-period weighted
  state/year regression. Common-adoption estimates can change from earlier
  versions; the old last-pre-period comparison is no longer used. A deletion
  from an originally staggered design retains that design's aggregation rule.
- Add named specifications with explicit complete-case sample comparisons and
  deterministic assignment sharing for compatible models.
- Add native and jackknife confidence intervals, compact/full output, and
  LaTeX/Markdown exports with explicit unavailable entries.
- Add structured method status codes and complete deletion support diagnostics.
- Add genuine CDH, stacked DiD, and LP-DiD event output and pointwise CI plots.
- Add a blocking pinned numerical upstream gate and a nonblocking latest
  official CDH R numerical monitor, with source-drift monitoring for DID-INT.
  See the compatibility documentation for its precise coverage.
