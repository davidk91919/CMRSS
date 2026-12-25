# For M effects, the q quantile is at most c when at least a fraction q
# of the effects are at most c. We need the first k with k / M >= q.

test_that("the 90th percentile depends on whose effects we test", {
  # Use the group sizes from the teacher study with distinct outcomes.
  # We only need the ranks here. The small examples below check p-values.
  d <- data.frame(z = rep(0:1, c(69, 164)), y = (1:233) / 233)
  set.seed(917)
  for (group in c("treat", "control", "all")) {
    fit <- cmrss(y ~ z, d, set = group, quantile = 0.9, nperm = 40,
                 scores = "stephenson", s = 2)
    # 90% of 164, 69 and 233 gives 147.6, 62.1 and 209.7.
    k <- switch(group, treat = 148, control = 63, all = 210)
    expect_equal(fit$test$k, k)
    expect_lt(fit$bounds$proportion[k - 1], 0.9)
    expect_gte(fit$bounds$proportion[k], 0.9)
  }
})

test_that("proportions copied from the limits select their own ranks", {
  d <- data.frame(z = rep(0:1, 50), y = (1:100) / 100)
  fit <- function(q) {
    cmrss(y ~ z, d, set = "all", quantile = q, nperm = 40,
          scores = "stephenson", s = 2)
  }
  set.seed(918)
  proportions <- fit(NULL)$bounds$proportion
  # In R, 100 * 0.07 is just above 7 and 100 * 0.29 is just below 29.
  # Rounding the product up or down can change the hypothesis.
  expect_equal(fit(proportions[7])$test$k, 7)
  expect_equal(fit(proportions[29])$test$k, 29)
  # The next number R can store above 0.07 is already above rank 7.
  expect_equal(fit(0.07 + 2^-56)$test$k, 8)
  expect_equal(fit(0.07 - 2^-56)$test$k, 7)
  # Here even multiplying by 100 loses the distinction between the
  # two requests. Both products round to 35, but only 35/100 is at
  # or below the proportion that CMRSS reports for rank 35.
  expect_equal(fit(35 / 100)$test$k, 35)
  expect_equal(fit(35 / 100 + 2^-54)$test$k, 36)
})

test_that("a positive quantile below the first proportion tests the minimum", {
  d <- data.frame(z = c(0, 0, 0, 0, 0, 1, 1), y = (1:7) / 10)
  set.seed(919)
  fit <- cmrss(y ~ z, d, set = "treat", quantile = 0.1, nperm = 100,
               scores = "stephenson", s = 2:3)
  expect_equal(fit$test$k, 1)
  set.seed(919)
  minimum <- cmrss(y ~ z, d, set = "treat", quantile = 1 / 2, nperm = 100,
                   scores = "stephenson", s = 2:3)
  expect_equal(fit$test$p.value, minimum$test$p.value)
})

test_that("cmrss tests the requested effect on all 21 assignments", {
  skip_if_not_installed("testthat", "3.2.0")
  d <- data.frame(z = c(0, 0, 0, 0, 0, 1, 1), y = (1:7) / 10)
  # Replace only the random draws. For controls CMRSS reverses z and y,
  # so we need every set of five ranks instead of every pair.
  enumerate <- function(n, m, nperm, batch_size, ...) {
    assignments <- utils::combn(n, m, FUN = function(rows) {
      as.numeric(seq_len(n) %in% rows)
    })
    expect_equal(ncol(assignments), nperm)
    fastRI::assignment_batches(assignments, batch_size)
  }
  local_mocked_bindings(complete_randomization_batches = enumerate,
                        .package = "fastRI")
  check <- function(group, q, k, p) {
    fit <- cmrss(y ~ z, d, set = group, quantile = q, c = 0,
                 scores = "stephenson", s = 2:3, nperm = 21)
    expect_equal(fit$test$k, k)
    expect_equal(fit$test$p.value, p)
  }

  # Only the observed pair (6,7) maximizes either rank sum. After
  # reversing groups and negating y, the controls also occupy the top
  # ranks. Among all seven effects we double the smaller p-value.
  check("treat", 0.9, 2, 1 / 21)
  check("control", 0.9, 5, 1 / 21)
  check("all", 0.9, 7, 2 / 21)

  # At rank 1 of 2 we allow one positive effect. Moving the largest
  # treated outcome below the others leaves treated ranks (1,7).
  # For s = 3, all six pairs with 7 and (5,6) reach the observed sum.
  # For s = 2, a p-value <= 7/21 requires ranks adding to at least
  # 10, adding only (4,6) to those seven pairs.
  check("treat", 1 / 2, 1, 8 / 21)

  # At rank 4 of 5 the adjusted control ranks are (1,4,5,6,7).
  # For s = 3 only omitting (1,2), (1,3) or (2,3) does as well.
  # For s = 2 no other pair gives a p-value as small as 3/21.
  check("control", 4 / 5, 4, 3 / 21)
  # Rank 6 of 7 allows one positive effect, so we test ranks 1 and 4.
  check("all", 0.8, 6, 2 * min(8 / 21, 3 / 21))
  # R rounds both products with 7 to 6. Just above 6/7, the hypothesis
  # permits no positive effects. The p-value must change with the rank.
  check("all", 6 / 7, 6, 6 / 21)
  check("all", 6 / 7 + 2^-53, 7, 2 / 21)
})

test_that("cmrss tests the requested effect on all 25 blocked assignments", {
  skip_if_not_installed("testthat", "3.2.0")
  skip_if_not(solver_available("highs"), "HiGHS not available")
  d <- data.frame(y = (1:10) / 10, z = rep(c(0, 0, 0, 0, 1), 2),
                  site = rep(1:2, each = 5))
  # We treat one unit per site. Pair each choice in site 1 with all
  # five choices in site 2. For controls we use the other four per site.
  assignments <- rbind(diag(5)[, rep(1:5, each = 5)],
                       diag(5)[, rep(1:5, 5)])
  enumerate <- function(treatment, strata, nperm, batch_size, ...) {
    expect_equal(nperm, ncol(assignments))
    draws <- if (sum(treatment) == 2) {
      assignments
    } else {
      1 - assignments
    }
    fastRI::assignment_batches(draws, batch_size)
  }
  local_mocked_bindings(blocked_randomization_batches = enumerate,
                        .package = "fastRI")
  check <- function(group, q, k, p) {
    fit <- cmrss(y ~ z | site, d, set = group, quantile = q, c = 0,
                 scores = "polynomial", s = 2:3, nperm = 25,
                 opt.method = "ILP_highs")
    expect_equal(fit$test$k, k)
    expect_equal(fit$test$p.value, p)
  }

  # Only (5,5) attains the maximum for either statistic.
  check("treat", 0.9, 2, 1 / 25)
  # Allowing one positive effect leaves ranks (1,5) or (5,1).
  # The larger standardized score is then (26 - 22) / sqrt(149.6).
  # Ten pairs have rank sum >= 7. Two more, (1,5) and (5,1), qualify
  # because their squared ranks add to 26.
  check("treat", 1 / 2, 1, 12 / 25)

  # At rank 7 of 8, we can move one control to the lowest rank after
  # negating y. We then omit rank 2 in one site and rank 1 in the other.
  # Only omitting (1,1), (1,2) or (2,1) does at least as well.
  check("control", 0.86, 7, 3 / 25)
  # Rank 9 of 10 allows one positive effect in total.
  check("all", 0.81, 9, 2 * min(12 / 25, 3 / 25))
})

test_that("a single proportion keeps its name or dimensions on the reported rank", {
  # Researchers can pass a named proportion or a one-cell matrix from
  # a table. At exactly 3/5 the old and new definitions agree, so the
  # reported rank and p-value should agree with the earlier interface.
  d <- data.frame(z = rep(0:1, each = 5), y = (1:10) / 10)
  run <- function(q) {
    set.seed(920)
    cmrss(y ~ z, d, set = "treat", quantile = q, scores = "stephenson",
          s = 2:3, nperm = 100)$test
  }
  plain <- run(0.6)
  expect_identical(plain$k, 3)
  named <- run(c(target = 0.6))
  expect_identical(named$k, c(target = 3))
  expect_equal(named$p.value, plain$p.value)
  cell <- matrix(0.6, dimnames = list("treated", "target"))
  tabulated <- run(cell)
  expect_identical(tabulated$k, matrix(3, dimnames = dimnames(cell)))
  expect_equal(tabulated$p.value, plain$p.value)
})
