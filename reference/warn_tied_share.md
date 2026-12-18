# Warn that many units sit at the lowest or at the highest outcome

Called by cmrss() when the user gave no s and the scores are polynomial.
It warns only when the shares in the observed outcomes, given as
tied_share or tied_share_highest, would change the values of zeta: with
matched pairs the set is zeta = 2 whatever the shares are.

## Usage

``` r
warn_tied_share(y, groups, nb, labels, lowest = TRUE, highest = FALSE)
```

## Arguments

- y:

  Outcomes.

- groups:

  The block of each unit, or one value for every unit.

- nb, labels:

  As in tied_share_for_blocks().

- lowest:

  Whether to look at the share at the lowest outcome, which sets the
  values of zeta for treated units.

- highest:

  Whether to look at the share at the highest outcome, which sets them
  for control units.

## Value

The observed shares at the lowest outcome, invisibly. Called for its
warning, which has class `"cmrss_tied_share_warning"`. One call gives at
most one warning.
