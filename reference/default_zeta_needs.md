# The lowest value of zeta, and how many values a set needs

The lowest value of zeta, and how many values a set needs

## Usage

``` r
default_zeta_needs(highest, tied_share)
```

## Arguments

- highest:

  The highest value of zeta.

- tied_share:

  The share b of the units at the lowest outcome, from
  tied_share_at_lowest().

## Value

A list with `lowest`, the lowest value of zeta before rounding, and
`needed`, the number of values the set needs. `needed` is 1 when the set
is the highest value alone.
