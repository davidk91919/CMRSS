# Whole numbers raised to a whole power, exactly, below 2^53

R's `^` calls the C library's pow(), which need not return a whole
number exactly. Repeated products of whole numbers below 2^53 are exact.

## Usage

``` r
exact_power_double(x, a)
```

## Arguments

- x:

  Whole numbers.

- a:

  A whole power, at least 1.
