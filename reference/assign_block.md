# Generate block-randomized treatment assignments

For each assignment fastRI draws independently within blocks and keeps
the observed number treated in each block. CMRSS uses the `"cpp_pairs"`
sampler, including for designs with larger blocks. Random draws require
R's default `sample.kind = "Rejection"`. A seed used with the previous
sampler can give different assignments.

## Usage

``` r
assign_block(block.sum, null.max = 10^4)
```

## Arguments

- block.sum:

  A block summary object from `summary_block`.

- null.max:

  Number of permutations to generate.

## Value

A double matrix with one row per unit in the original order and one
column per assignment.
