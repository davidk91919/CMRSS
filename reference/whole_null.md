# Whole-number null statistics, kept with what later comparisons need

An interval function asks for the p-value at thousands of values of c
against one set of null statistics. So the null statistics are sorted
once here, and the scores they were added from are kept, and neither is
computed again for each p-value.

## Usage

``` r
whole_null(stats, whole.scores)
```

## Arguments

- stats:

  Whole-number null statistics in RIQITE's form, one for each
  assignment.

- whole.scores:

  The whole-number scores they were added from.

## Value

A list of class `"cmrss_whole_null"` with the statistics in the order of
the assignments (`stats`), the permutation that sorts them from smallest
to largest (`ascending`), the sorted statistics (`sorted`), and the
scores (`scores`).
