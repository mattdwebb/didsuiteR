# Changelog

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
