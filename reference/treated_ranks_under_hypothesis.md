# Ranks of the treated units under the hypothesis

The ranks that give the smallest rank sum when at most n - k units may
have effects above c: every treated outcome is lowered by c, and the
min(m, n - k) treated units with the largest outcomes, which may have
any effect, are lowered without limit and so take the lowest ranks.

## Usage

``` r
treated_ranks_under_hypothesis(Z, Y, k, c, ind.sort.treat = NULL)
```

## Arguments

- Z:

  An n-dimensional binary treatment assignment vector.

- Y:

  An n-dimensional observed outcome vector.

- k:

  Quantile index (between 1 and n).

- c:

  Threshold for the null hypothesis.

- ind.sort.treat:

  Optional pre-computed sorted treatment indices.

## Value

The ranks of the treated units, in the order of the units.
