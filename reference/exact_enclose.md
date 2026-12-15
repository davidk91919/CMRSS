# Whole numbers lo and hi with lo \<= 2^G (r / d)^(a / q) \<= hi

Whole numbers lo and hi with lo \<= 2^G (r / d)^(a / q) \<= hi

## Usage

``` r
exact_enclose(r, d, a, q, G)
```

## Arguments

- r:

  Ranks, each at most d.

- d:

  Ranks, recycled to the length of r.

- a, q:

  The exponent a / q.

- G:

  Binary digits.

## Value

A list of bigz vectors lo and hi.
