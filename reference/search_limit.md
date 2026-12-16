# Confidence limit as the exact infimum of the non-rejected thresholds

Given a bracket the caller has already checked — `f` positive at `c.min`
and not positive at `c.max` — returns the infimum of the set of
thresholds at which the test does not reject. Because `f` is constant
strictly between consecutive breakpoints, that infimum is a breakpoint,
and the interval it starts is found by a binary search rather than by
stepping.

## Usage

``` r
search_limit(f, breakpoints, probes, c.min, c.max)
```

## Arguments

- f:

  Non-increasing function of the threshold, positive where the test
  rejects.

- breakpoints:

  Sorted candidate thresholds from
  [`min_stat_breakpoints`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat_breakpoints.md).

- probes:

  Output of
  [`interval_probes`](https://bowers-illinois-edu.github.io/CMRSS/reference/interval_probes.md)
  for the same breakpoints.

- c.min, c.max:

  The bracket the caller has already evaluated.

## Value

The confidence limit, exactly.

## Why the probe points sit between breakpoints

`min_stat` ranks with `ties.method = "first"` (`R/CMRSS_CRE.R:278`).
Exactly at a breakpoint \\Y_i - c\\ equals some \\Y_j\\, and which of
the two the ranking puts first depends on their order in the input
vector, not on the data. So the value of `f` at a breakpoint agrees
sometimes with the interval below it and sometimes with the interval
above: on the 12-unit block used in
`tests/testthat/test-min_stat-breakpoints.R` the split is 18 and 18.
Evaluating there would therefore make the answer depend on unit
ordering. Probing the open intervals instead avoids the ties entirely,
and leaves this function unaffected by any later change to the tie rule.

Reporting the infimum is the conservative choice. Where the non-rejected
set is open at its left end, no smallest non-rejected threshold exists;
returning the infimum makes the reported interval contain every
non-rejected threshold, which is what an inverted test has to do.
