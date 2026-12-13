# Null statistics for several rank scores from the same assignments

The null statistics of each score, added without rounding where the
score has whole numbers and as in
[`null_dist_multiple`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist_multiple.md)
where it does not. Without `Z.perm` the assignments are drawn as
[`null_dist_multiple()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist_multiple.md)
draws them, one call of `sample.int(n, m)` for each assignment in chunks
of `chunk_size`, so a seed gives the same assignments as before 0.2.24.

## Usage

``` r
null_stats_cre(
  n,
  m,
  methods.list,
  nperm = 10^5,
  Z.perm = NULL,
  chunk_size = 1000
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

## Value

A list with one element for each score. For a score with whole numbers
the element comes from
[`whole_null()`](https://bowers-illinois-edu.github.io/CMRSS/reference/whole_null.md).
For a score with no whole-number form it is a numeric vector.
