# Largest whole number x with x^q \<= N, for each element of N

Largest whole number x with x^q \<= N, for each element of N

## Usage

``` r
exact_iroot(N, q, approx, W)
```

## Arguments

- N:

  Whole numbers (bigz), at least 1.

- q:

  The root, a whole number.

- approx:

  The root of N / 2^(q W) in doubles, which only sets the starting
  point.

- W:

  As in exact_enclose().

## Value

Whole numbers (bigz).
