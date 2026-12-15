# Whole numbers for scores that a user supplies as ordinary numbers

Each score is read as the decimal that R prints for it with 15
significant digits, so 0.8 is read as 8/10 and not as the binary
fraction that R stores, which is slightly above 8/10. Every such decimal
is a whole number times a power of 10. Multiplying every score by one
power of 10 makes each a whole number, and multiplying every score by
one positive number changes no comparison between two sums. The whole
numbers are then added without rounding error and compared with no
tolerance. With the scores (1:10) / 10, the sums 0.8 + 0.9 and 0.7 + 1
are then equal, as they are on paper.

## Usage

``` r
whole_supplied_score(score, equal_counts)
```

## Arguments

- score:

  The scores, one for each rank.

- equal_counts:

  TRUE when every assignment has the same number of treated units.

## Value

Whole numbers in RIQITE's form, or NULL when the scores keep the
ordinary route: when a score is missing or infinite, or when a score is
negative and `equal_counts` is FALSE.

## Details

RIQITE's whole numbers cannot be negative, so negative scores are raised
by the smallest score. That adds m times the same number to every sum of
m scores, and it changes no comparison when every assignment has m
treated units. A supplied matrix whose columns have unequal numbers of
treated units, together with a negative score, keeps the ordinary
numbers and the tolerance, as CMRSS 0.2.24 did.
