# Cache of coefficient matrices keyed on the threshold

The coefficient matrices that `comb_matrix_block` and
`max_comb_matrix_block_stratum` build depend on the threshold `c` but
not on the quantile index `k`, while the optimization that consumes them
depends on `k` through the coverage bound `p`. The confidence-interval
loop runs over every `k` and revisits the same thresholds, so without a
cache the same matrices are rebuilt many times. Profiling in
`Memos/cmrss_memos/memo_cmrss_reuse_2026-09-07.qmd` recorded 520
rebuilds in a single interval.

## Usage

``` r
memoize_on_threshold(builder)
```

## Arguments

- builder:

  A function of one numeric argument returning the coefficient object
  for that threshold.

## Value

A function of one numeric argument with the same values as `builder`,
backed by a cache private to this call.

## Details

Keys are formatted with 17 significant digits, which round-trips a
double exactly, so two thresholds share a cache entry only when they are
the same number.
