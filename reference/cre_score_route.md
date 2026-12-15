# Which route a score takes in null_stats_cre()

A polynomial degree with more than three decimals stops with an error
here, whatever the route, because Jake decided on 2026-12-14 that CMRSS
reads every degree in a completely randomized experiment as a decimal
with at most three decimals.

## Usage

``` r
cre_score_route(n, method.list, equal_counts)
```

## Arguments

- n:

  Number of units.

- method.list:

  A score specification as in
  [`rank_score`](https://bowers-illinois-edu.github.io/CMRSS/reference/rank_score.md).

- equal_counts:

  TRUE when every assignment has the same number of treated units.

## Value

"exact", "whole", or "double".
