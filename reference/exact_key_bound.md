# Bound on the error of a key, from the parts that the derivation names

Bound on the error of a key, from the parts that the derivation names

## Usage

``` r
exact_key_bound(lt, L, s, pe, adds, term_err)
```

## Arguments

- lt:

  The key's first term, e log(R / n).

- L:

  The key.

- s:

  The sum of (r / R)^e below the top rank.

- pe:

  The sum of the terms' own bounds, w(r) (term_err \|v\| + 2).

- adds:

  b + nb, the bound on the error of adding the terms, in units of u s.

- term_err:

  exact_term_err(n).
