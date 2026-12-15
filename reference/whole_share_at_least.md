# Share of whole-number null statistics at or above a whole number

Share of whole-number null statistics at or above a whole number

## Usage

``` r
whole_share_at_least(stat.null, stat.min)

whole_share_at_least_r(stat.null, stat.min)
```

## Arguments

- stat.null:

  Null statistics from
  [`whole_null()`](https://bowers-illinois-edu.github.io/CMRSS/reference/whole_null.md).

- stat.min:

  One whole number in RIQITE's form.

## Value

The share of the null statistics at least as large as `stat.min`, with
equal numbers tied and no others.

## Details

The search is in C++, because finding the confidence limits needs it
tens of thousands of times. `whole_share_at_least_r()` does the same
search in R. The tests compare the two, and nothing else calls it.
