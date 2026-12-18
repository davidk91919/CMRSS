# The lines of print.cmrss() that report the values of zeta

Jake decided on 2026-12-14 that print() says "values of zeta", keeps one
line when every block's set runs from 1.01 to the block's size, and adds
one line, with the range and the reason, for each block that differs.
The team lead read the decision as one summary line that ends with ",
except:" and then those lines.

## Usage

``` r
cmrss_zeta_lines(x, s = x$s, share = x$tied_share, argument = "tied_share")
```

## Arguments

- x:

  An object returned by
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  with polynomial scores.

- s:

  The values of zeta to report: those for treated units, `x$s`, or those
  for control units, `x$s_control`.

- share:

  The share that the user gave for those values, one for each block:
  `x$tied_share` or `x$tied_share_highest`.

- argument:

  The name of the argument that holds `share`.

## Value

A character vector, one element per line.
