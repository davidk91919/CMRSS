# The lines of print.cmrss() that report the values of zeta

Jake decided on 2026-12-14 that print() says "values of zeta", keeps one
line when every block's set runs from 1.01 to the block's size, and adds
one line, with the range and the reason, for each block that differs.
The team lead read the decision as one summary line that ends with ",
except:" and then those lines.

## Usage

``` r
cmrss_zeta_lines(x)
```

## Arguments

- x:

  An object returned by
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  with polynomial scores.

## Value

A character vector, one element per line.
