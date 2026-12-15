# Key of the sum over one set of ranks, plus copies of one more term

Key of the sum over one set of ranks, plus copies of one more term

## Usage

``` r
exact_key_one(ranks, e, n, extra = NULL, count = 0)
```

## Arguments

- ranks:

  The ranks, in any order.

- e, n:

  As in exact_keys_matrix().

- extra:

  A rank whose term is added `count` times, to bound terms that are not
  known individually; NULL for none.

- count:

  How many times the term of `extra` is added.

## Value

A numeric vector with elements L and eps.
