# Sort keys and find where the order between neighbors is proven

Sort keys and find where the order between neighbors is proven

## Usage

``` r
exact_certified_blocks(L, eps)
```

## Arguments

- L:

  Keys.

- eps:

  Their bounds.

## Value

A list with `order`, the permutation that sorts L, and `block`, which
numbers the runs of the sorted keys. Every sum in one block is below
every sum in a later block. Within a block the keys do not decide.
