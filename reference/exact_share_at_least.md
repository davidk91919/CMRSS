# Share of the null statistics at least as large as an observed one

Share of the null statistics at least as large as an observed one

## Usage

``` r
exact_share_at_least(x, treated)
```

## Arguments

- x:

  From exact_null_new().

- treated:

  The ranks of the treated units under the hypothesis.

## Value

A count divided by the number of draws, as whole_share_at_least() and
share_at_least() return, so that equal counts give equal shares in the
combined test.
