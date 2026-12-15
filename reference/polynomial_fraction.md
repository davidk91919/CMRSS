# The exponent zeta - 1 of a polynomial score as a fraction a / q

CMRSS reads the degree zeta as a decimal with at most three decimals, so
that zeta - 1 = a / q with q dividing 1000. A degree with more decimals
stops with an error: Jake decided on 2026-12-14 that the user should
then choose the test, for example 2.472 for 2.47213595.

## Usage

``` r
polynomial_fraction(degree)
```

## Arguments

- degree:

  The degree zeta, one finite number.

## Value

A list with a and q, whole numbers stored as doubles, in lowest terms, q
\> 0.
