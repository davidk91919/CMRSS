# Thresholds at which the combined statistic can change

Returns the sorted, unique set of within-block treated-minus-control
outcome differences. These are the only values of the threshold `c` at
which
[`min_stat`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat.md),
and therefore the combined statistic built from it, can change value.

## Usage

``` r
min_stat_breakpoints(Z, Y, block, block.sum = NULL)
```

## Arguments

- Z:

  An \\n\\ dimensional treatment assignment vector.

- Y:

  An \\n\\ dimensional observed outcome vector.

- block:

  An \\n\\ dimensional vector giving each unit's block.

- block.sum:

  Optional precomputed output of `summary_block`.

## Value

A sorted numeric vector of candidate thresholds, with at most \\\sum_b
m_b (n_b - m_b)\\ elements.
