# Smallest test statistic under the hypothesis, without rounding

Smallest test statistic under the hypothesis, without rounding

## Usage

``` r
whole_min_stat(Z, Y, k, c, whole.scores, ind.sort.treat = NULL)
```

## Arguments

- Z:

  An n-dimensional binary treatment assignment vector.

- Y:

  An n-dimensional observed outcome vector.

- k:

  Quantile index (between 1 and n).

- c:

  Threshold for the null hypothesis.

- whole.scores:

  Whole-number scores from
  [`whole_rank_score()`](https://bowers-illinois-edu.github.io/CMRSS/reference/whole_rank_score.md).

- ind.sort.treat:

  Optional pre-computed sorted treatment indices.

## Value

One whole number in RIQITE's form.
