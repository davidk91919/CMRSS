# Generate complete randomization assignments

Generates a matrix of permuted treatment assignments for completely
randomized experiments.

## Usage

``` r
assign_CRE(n, m, nperm)
```

## Arguments

- n:

  Total number of units.

- m:

  Number of treated units.

- nperm:

  Number of permutations. If Inf, generates all possible assignments.

## Value

An n x nperm matrix where each column is a permuted treatment
assignment.

## Details

For finite samples CMRSS uses fastRI's `"cpp_rule"` sampler. Random
draws require R's default `sample.kind = "Rejection"`. A fixed seed can
give different assignments from CMRSS 0.3.1.9000. With `nperm = Inf`
CMRSS still lists every assignment in
[`utils::combn()`](https://rdrr.io/r/utils/combn.html) order without
sampling.
