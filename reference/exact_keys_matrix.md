# Keys of the sums over many sets of ranks at once

Keys of the sums over many sets of ranks at once

## Usage

``` r
exact_keys_matrix(X, e, n, from = rep(1L, ncol(X)), m_total = nrow(X))
```

## Arguments

- X:

  An integer matrix of ranks. Each column holds one set, sorted from
  largest to smallest.

- e:

  The exponent zeta - 1 as a double.

- n:

  Number of units.

- from:

  For each column, the first row that counts. Rows above it are left
  out, which is how a block of sets that share their top ranks is keyed
  on the ranks after those (exact_order.R).

- m_total:

  The number of ranks in each full set. When X holds only the largest
  nrow(X) of them, each of the m_total - nrow(X) ranks not held is below
  the last one held, and the bound grows by their largest possible sum.

## Value

A list with the keys L and their bounds eps, one for each column.
