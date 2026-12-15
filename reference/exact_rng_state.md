# The generator's state before a chunk of draws, created if missing

A fresh R session has no state until the first draw, which seeds the
generator from the clock. set.seed(NULL) does the same thing now, so
that the state before the first chunk can be kept.

## Usage

``` r
exact_rng_state()
```
