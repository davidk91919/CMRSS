# Sums of several sets of scores over the treated units, without rounding

The confidence limits need the observed statistic of every score at
thousands of values of c. This C++ code adds the scores at the treated
ranks directly, where
[`RIQITE::whole_sums()`](https://li-xinran.github.io/RIQITE/reference/whole_sums.html)
multiplies a whole matrix of scores by a column of 0s and 1s for each
score.

## Usage

``` r
whole_sums_at_ranks(ranks, scores)
```

## Arguments

- ranks:

  The ranks of the treated units, each a different whole number from 1
  to the number of units.

- scores:

  A list of whole-number scores in RIQITE's form, each with one score
  for every rank.

## Value

A list with one whole number in RIQITE's form for each element of
`scores`, in the same order.
