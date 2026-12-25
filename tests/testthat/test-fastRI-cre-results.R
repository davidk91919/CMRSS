# Test the study and score choices from the historical 0.2.25 analysis
# on a new set of draws. An error in the larger p-value is invisible
# in the combined p-value. Record each one at the public interface.
test_that("cmrss reproduces both tests and all limits on the four fastRI samples", {
  skip_if_not_installed("testthat", "3.2.0")
  y <- 1:64
  z <- as.numeric(y %in% c(seq(2, 59, 3), 61:64))
  B <- 1001L
  set.seed(902)
  samples <- lapply(list(z, 1 - z, z, 1 - z), function(group) {
    fastRI::complete_randomization_batches(
      length(group), sum(group), B, batch_size = B, sampler = "cpp_rule"
    )()
  })
  state <- .Random.seed
  original <- CMRSS::comb_p_val_cre
  observed <- numeric()
  record <- function(...) {
    value <- original(...)
    observed <<- c(observed, value)
    value
  }
  local_mocked_bindings(comb_p_val_cre = record, .package = "CMRSS")
  parameters <- list(stephenson = c(2, 6, 10, 30), polynomial = c(1.01, 2, 6.5, 30))
  for (family in names(parameters)) {
    s <- parameters[[family]]
    methods <- lapply(s, function(value) {
      if (family == "polynomial") {
        return(list(name = "Polynomial", r = value, std = TRUE, scale = FALSE))
      }
      list(name = "Stephenson", s = value, scale = FALSE)
    })
    # Supplying the matrices bypasses all sampling. For control effects
    # we have already switched the labels when drawing samples 2 and 4.
    p <- c(original(z, y, 64, 0, methods, Z.perm = samples[[1]], nperm = B),
           original(1 - z, -y, 64, 0, methods, Z.perm = samples[[2]], nperm = B))
    lower <- function(group, outcome, A) {
      com_conf_quant_larger_cre(group, outcome, methods, nperm = B, set = "treat",
                                Z.perm = A, alpha = 0.025, tol = 0.01)
    }
    treated <- lower(z, y, samples[[3]])
    control <- lower(1 - z, -y, samples[[4]])
    expect_identical(.Random.seed, state)
    expect_true(all(p > 0 & p < 0.5))
    expect_true(any(is.finite(treated)) && any(is.finite(control)))
    if (family == "stephenson") {
      # Check both sides independently with arbitrary precision integers.
      # The limit for the largest effect must be the first grid point
      # where the reference test no longer rejects at alpha / 2.
      for (i in 1:2) {
        group <- list(z, 1 - z)[[i]]
        outcome <- list(y, -y)[[i]]
        reference <- function(bound, A) {
          ref_combined_count(group, outcome, 64, bound, methods, A) / B
        }
        expect_equal(p[i], reference(0, samples[[i]]), tolerance = 1e-14)
        limit <- max(list(treated, control)[[i]])
        expect_gt(reference(limit, samples[[i + 2]]), 0.025)
        expect_lte(reference(limit - 0.01, samples[[i + 2]]), 0.025)
      }
    }
    observed <- numeric()
    set.seed(902)
    fit <- cmrss(y ~ z, data.frame(y, z), quantile = 1, c = 0, set = "all",
                 scores = family, s = s, nperm = B, alpha = 0.05, tol = 0.01)
    expect_identical(.Random.seed, state)
    expect_identical(observed, p)
    expect_identical(fit$test$p.value, min(1, 2 * min(p)))
    expect_identical(fit$bounds$lower, sort(c(treated, control)))
  }
})

test_that("reconstructing a tied polynomial sum restores every missing rank", {
  skip_if_not_installed("testthat", "3.2.0")
  # Force CMRSS to keep just the 64 largest ranks of 70. We can test
  # both labelings without allocating hundreds of megabytes.
  n <- 180L
  B <- 13L
  local_mocked_bindings(exact_store_budget = 64L * B, .package = "CMRSS")
  method <- list(name = "Polynomial", r = 32, std = TRUE, scale = FALSE)
  for (m in c(70L, 110L)) {
    set.seed(906)
    A <- fastRI::complete_randomization_batches(
      n, m, B, batch_size = B, sampler = "cpp_rule"
    )()
    state <- .Random.seed
    set.seed(906)
    x <- CMRSS:::null_stats_cre(n, m, list(method), B, chunk_size = 4L)[[1]]
    store <- x$store
    expect_identical(.Random.seed, state)
    expect_equal(store$K, 64)
    expect_null(store$Z.perm)
    expect_false(x$in_double)
    expect_true(length(store$seeds) == 4L)
    # Query a statistic that ties the final draw exactly. Deciding
    # whether to count it requires the last six ranks of that draw.
    z <- A[, B]
    expected <- ref_count(z, 1:n, n, 0, method, A) / B
    set.seed(907)
    before <- .Random.seed
    p <- CMRSS:::pval_cre(z, 1:n, n, 0, method, stat.null = x)
    expect_equal(p, expected, tolerance = 1e-14)
    expect_true(exists(as.character(B), envir = store$cache, inherits = FALSE))
    expect_identical(.Random.seed, before)

    # Cross batch boundaries, request a column twice and revisit the
    # last draw from the cache. The retained group changes at half.
    ids <- c(13L, 4L, 5L, 1L, 10L, 4L, 9L, 12L)
    ranks <- vapply(ids, function(j) {
      rev(which(A[, j] == as.integer(m < n / 2)))
    }, integer(70))
    expect_identical(CMRSS:::exact_store_full(store, ids), ranks)
    expect_identical(.Random.seed, before)
  }
})

test_that("CMRSS reconstructs ranks across a batch shortened to save memory", {
  skip_if_not_installed("testthat", "3.2.0")
  n <- 2101L
  m <- 800L
  B <- 501L
  local_mocked_bindings(exact_store_budget = 64L * B, .package = "CMRSS")
  method <- list(name = "Polynomial", r = 2.5, std = TRUE, scale = FALSE)
  set.seed(910)
  A <- fastRI::complete_randomization_batches(
    n, m, B, batch_size = B, sampler = "cpp_rule"
  )()
  state <- .Random.seed
  set.seed(910)
  store <- CMRSS:::null_stats_cre(n, m, list(method), B)[[1]]$store
  expect_identical(.Random.seed, state)
  # The requested 1,000 columns exceed one million entries. Only 475 fit.
  expect_equal(store$chunk_size, floor(1e6 / n))
  expect_length(store$seeds, 2L)
  ids <- c(475L, 476L, B)
  expected <- vapply(ids, function(j) { rev(which(A[, j] == 1)) }, integer(m))
  expect_identical(store$sets[, ids], expected[1:64, ])
  expect_identical(CMRSS:::exact_store_full(store, ids), expected)
  expect_identical(.Random.seed, state)
})

test_that("even failed reconstruction leaves subsequent random draws unchanged", {
  skip_if_not_installed("testthat", "3.2.0")
  local_mocked_bindings(exact_store_budget = 64L * 5L, .package = "CMRSS")
  method <- list(name = "Polynomial", r = 32, std = TRUE, scale = FALSE)
  set.seed(911)
  store <- CMRSS:::null_stats_cre(180, 70, list(method), 5L)[[1]]$store
  # Fail after consuming a random number from the saved state.
  local_mocked_bindings(complete_randomization_batches = function(...) {
    function(...) {
      runif(1)
      stop("forced replay error")
    }
  }, .package = "fastRI")
  set.seed(912)
  state <- .Random.seed
  on.exit(assign(".Random.seed", state, envir = globalenv()), add = TRUE)
  expect_error(CMRSS:::exact_store_full(store, 3L), "forced replay error")
  expect_identical(.Random.seed, state)
  rm(".Random.seed", envir = globalenv())
  expect_error(CMRSS:::exact_store_full(store, 3L), "forced replay error")
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("each group's default polynomial scores use its own fastRI draws", {
  # Use the same outcomes as tied_cre(). The two score choices can
  # give identical limits, so compare against each group's actual draws.
  set.seed(301)
  z <- sample(rep(c(1, 0), c(15, 15)))
  unused <- sample(c(rep(0, 18), seq_len(12)))
  y <- round(rnorm(30) + z, 2)
  methods <- function(b) {
    degree <- CMRSS:::default_degrees(30, tied_share = b)
    lapply(degree, function(r) {
      list(name = "Polynomial", r = r, std = TRUE, scale = FALSE)
    })
  }
  draw <- function(B) {
    fastRI::complete_randomization_batches(30, 15, B, batch_size = B, sampler = "cpp_rule")()
  }
  for (b in c(0.6, 0)) {
    set.seed(11)
    A <- draw(500)
    B <- draw(500)
    # The 14th of 15 control effects corresponds to k = 29 of 30.
    p <- comb_p_val_cre(1 - z, -y, 29, 0, methods(b), Z.perm = A, nperm = 500)
    lower <- com_conf_quant_larger_cre(1 - z, -y, methods(b), Z.perm = B, tol = 0.1)
    set.seed(11)
    fit <- cmrss(y ~ z, data.frame(y, z), set = "control", quantile = 0.9,
                 tied_share_highest = b, nperm = 500, tol = 0.1)
    expect_identical(fit$test$p.value, p)
    expect_identical(fit$bounds$lower, lower)

    set.seed(13)
    A <- draw(300)
    B <- draw(300)
    tr <- com_conf_quant_larger_cre(z, y, methods(b), Z.perm = A, tol = 0.1)
    co <- com_conf_quant_larger_cre(1 - z, -y, methods(0.8), Z.perm = B, tol = 0.1)
    set.seed(13)
    both <- cmrss(y ~ z, data.frame(y, z), alpha = 0.1, nperm = 300, tol = 0.1,
                  tied_share = b, tied_share_highest = 0.8)
    expect_identical(both$bounds$lower, sort(c(tr, co)))
  }
})
