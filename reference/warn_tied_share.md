# Warn that many units sit at the lowest outcome

Called by cmrss() when the user gave neither tied_share nor s and the
scores are polynomial. It warns only when the shares in the observed
outcomes, given as tied_share, would change the values of zeta: with
matched pairs the set is zeta = 2 whatever the shares are.

## Usage

``` r
warn_tied_share(y, groups, nb, labels)
```

## Arguments

- y:

  Outcomes.

- groups:

  The block of each unit, or one value for every unit.

- nb, labels:

  As in tied_share_for_blocks().

## Value

The observed shares, invisibly. Called for its warning, which has class
`"cmrss_tied_share_warning"`.
