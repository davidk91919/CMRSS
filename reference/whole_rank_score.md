# Whole-number scores for a named rank score

Whole-number scores for a named rank score

## Usage

``` r
whole_rank_score(n, method.list)
```

## Arguments

- n:

  Number of units.

- method.list:

  A score specification as in
  [`rank_score`](https://bowers-illinois-edu.github.io/CMRSS/reference/rank_score.md).

## Value

Whole-number scores for ranks 1 to n in RIQITE's form, or `NULL` when
the score has no whole-number form here. The scores order every sum over
a fixed number of treated units as `rank_score(n, method.list)` does.
Polynomial scores return `NULL`, because they take the route of
R/exact_order.R.
