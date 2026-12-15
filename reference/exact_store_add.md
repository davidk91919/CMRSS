# Add the sets of a chunk of assignments, starting at column `first`

Add the sets of a chunk of assignments, starting at column `first`

## Usage

``` r
exact_store_add(store, X, first, seed = NULL)
```

## Arguments

- store:

  From exact_store_new().

- X:

  A matrix of the kept group's ranks, one column per assignment, each
  sorted from largest to smallest.

- first:

  The number of the chunk's first assignment.

- seed:

  The generator's state before the chunk was drawn, or NULL.
