# Smallest index at which a monotone predicate first holds

Binary search over `1:n` for the smallest index where `is_true` holds,
assuming it is false up to some point and true thereafter. Used so that
locating a confidence limit costs \\O(\log n)\\ evaluations of the test
statistic instead of the linear walk the previous search performed.

## Usage

``` r
binary_search_first(is_true, n)
```

## Arguments

- is_true:

  A function of an integer index returning a single logical, false then
  true as the index increases.

- n:

  Length of the index range.

## Value

The smallest index where `is_true` holds, or `NA_integer_` if it never
does.
