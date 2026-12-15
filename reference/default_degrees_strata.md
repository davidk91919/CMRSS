# Default values of zeta for each stratum

Default values of zeta for each stratum

## Usage

``` r
default_degrees_strata(nb, tied_share = 0)
```

## Arguments

- nb:

  The sizes of the strata.

- tied_share:

  The share b of each stratum's units at that stratum's lowest outcome,
  recycled to the length of nb.

## Value

A list with one set of values for each stratum, all of the same length.
