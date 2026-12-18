# Why a set starts above 1.01: the share that the user gave

cmrss() does not compute the share from the outcomes, so print() reports
it as the user's argument and not as a fact about the data.

## Usage

``` r
zeta_tie_reason(b, argument = "tied_share")
```

## Arguments

- b:

  The share.

- argument:

  The argument that holds it: "tied_share" or "tied_share_highest".
