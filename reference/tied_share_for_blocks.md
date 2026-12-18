# The share b that cmrss() uses for each block

The share b that cmrss() uses for each block

## Usage

``` r
tied_share_for_blocks(tied_share, nb, labels, name = "tied_share")
```

## Arguments

- tied_share:

  The argument of cmrss(): NULL, one number from 0 to 1, or one number
  for each block, in the order of the levels of the block factor or with
  the block labels as names.

- nb:

  The sizes of the blocks, or the number of units without blocks.

- labels:

  The block labels, in the order of nb, or NULL without blocks.

- name:

  The name of the argument, for the messages: "tied_share" or
  "tied_share_highest".

## Value

One share for each block. NULL gives 0 in every block.
