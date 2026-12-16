# One probe point strictly inside each constancy interval

The breakpoints cut the real line into intervals on which the combined
statistic is constant. This returns one point from each, chosen so it
does not depend on whatever bracket a particular search happens to use.
That matters because `com_block_conf_quant_larger_trt` runs a separate
search for every quantile index with a different upper bracket:
bracket-dependent probes would make each search ask for thresholds no
other search asks for, and the coefficient cache would rarely hit.

## Usage

``` r
interval_probes(breakpoints)
```

## Arguments

- breakpoints:

  Sorted candidate thresholds from
  [`min_stat_breakpoints`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat_breakpoints.md).

## Value

A numeric vector the same length as `breakpoints`, whose \\i\\th entry
lies strictly between the \\i\\th breakpoint and the next one, and above
the last breakpoint for the final entry.
