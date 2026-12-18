# The score parameters for one group

The score parameters for one group

## Usage

``` r
cmrss_score_parameters(s, share, scores, n, m, alpha, nb, blocked)
```

## Arguments

- s:

  The argument of cmrss(), or NULL for the default.

- share:

  One share for each block: tied_share for treated units,
  tied_share_highest for control units.

- scores, n, m, alpha, nb:

  As in cmrss().

- blocked:

  Whether the experiment has blocks.

## Value

The values that the user gave, or the default for the scores: a vector,
or with polynomial scores and blocks a list with one set for each block.
