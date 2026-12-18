# The lines about the values of zeta for the groups in `set`

With set = "all" cmrss() uses one set of values of zeta for treated
units and one for control units. When the two are the same, print()
reports them once, as CMRSS 0.3.0 did. When they differ, it reports each
under the name of its group.

## Usage

``` r
cmrss_zeta_lines_groups(x)
```

## Arguments

- x:

  An object returned by
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  with polynomial scores.

## Value

A character vector, one element per line.
