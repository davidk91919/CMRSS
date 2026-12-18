# What the warning says about the units tied at one end of the outcomes

What the warning says about the units tied at one end of the outcomes

## Usage

``` r
tied_share_advice(y, groups, nb, labels, end)
```

## Arguments

- y, groups, nb, labels:

  As in warn_tied_share().

- end:

  "lowest", for the share that sets the values of zeta for treated
  units, or "highest", for the share that sets them for control units.

## Value

A list with `observed`, the observed share in each block, and `text`,
the sentences for the warning, or NULL when the observed shares would
not raise a lowest value of zeta.
