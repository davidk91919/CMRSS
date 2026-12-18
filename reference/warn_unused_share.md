# Warn that cmrss() did not use a share that the user gave

CMRSS 0.3.0 used tied_share for control units, and its warning offered
tied_share to a user who called cmrss() with set = "control". Such a
user now gets other limits, so cmrss() says why.

## Usage

``` r
warn_unused_share(set, given_lowest, given_highest)
```

## Arguments

- set:

  The argument of cmrss().

- given_lowest, given_highest:

  Whether the user gave tied_share and tied_share_highest.

## Value

NULL, invisibly. Called for its warning, which has class
`"cmrss_unused_share_warning"`.
