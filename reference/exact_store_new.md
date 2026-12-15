# A new store for D assignments of m treated units among n

A new store for D assignments of m treated units among n

## Usage

``` r
exact_store_new(n, m, D, contexts, chunk_size, Z.perm = NULL)
```

## Arguments

- n, m:

  Numbers of units and of treated units.

- D:

  Number of assignments.

- contexts:

  One element of exact_context() for each degree.

- chunk_size:

  Assignments per chunk of draws.

- Z.perm:

  The caller's matrix of assignments, or NULL when CMRSS draws them.

## Value

An environment, so that the cache of rebuilt sets is shared by every
degree that uses the store.
