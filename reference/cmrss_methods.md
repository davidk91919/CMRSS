# The rank statistics for one group, as the lower-level functions take them

The rank statistics for one group, as the lower-level functions take
them

## Usage

``` r
cmrss_methods(s, scores, nb, blocked)
```

## Arguments

- s:

  Score parameters from cmrss_score_parameters(). A list holds one set
  of values of zeta for each block. A vector is used in every block.

- scores, nb, blocked:

  As in cmrss_score_parameters().

## Value

One specification per statistic without blocks, and one list of block
specifications per statistic with blocks.
