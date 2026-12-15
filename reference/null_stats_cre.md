# Null statistics for several rank scores from the same assignments

Null statistics for several rank scores from the same assignments

## Usage

``` r
null_stats_cre(
  n,
  m,
  methods.list,
  nperm = 10^5,
  Z.perm = NULL,
  chunk_size = 1000,
  whole.supplied = NULL
)
```

## Arguments

- n:

  Total number of units.

- m:

  Number of treated units.

- methods.list:

  A list of method specifications.

- nperm:

  Number of permutations.

- Z.perm:

  Optional pre-computed permutation matrix.

- chunk_size:

  Integer chunk size used to generate permutations when `Z.perm` is
  `NULL`. Smaller values use less memory.

- whole.supplied:

  Whole-number scores from whole_supplied_score(). When given,
  methods.list is ignored and the result has one element, for these
  scores.

## Value

A list with one element for each score: an object from
[`exact_null_new()`](https://bowers-illinois-edu.github.io/CMRSS/reference/exact_null_new.md)
for a polynomial score, one from
[`whole_null()`](https://bowers-illinois-edu.github.io/CMRSS/reference/whole_null.md)
for a score with whole numbers, and a numeric vector otherwise.
