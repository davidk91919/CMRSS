# The share of tied units that sets the lowest value of zeta for effects
# among control units.
#
# For effects among treated units cmrss() ranks y. When a share b of the
# units have the lowest y and b is above 0.375, slide 7 of Jake's deck of
# 2026-12-11 recommends the lowest zeta (1 + 1 / log(1 / b)) / 2 in place of
# 1.01, and the user gives b in tied_share.
#
# For effects among control units cmrss() calls the control units treated and
# ranks -y. Jake decided on 2026-12-17 that the share b for control units is
# the share at the lowest value of -y, which is the share at the highest y
# ("choice A"). CMRSS 0.3.0 used the share at the lowest y for both groups.
# In the simulation behind the decision
# (Memos/xinran_degrees_2026-12/deck/control_ties/report.md in the paper's
# repository) 80 percent of the units had y(0) = 0, the lowest y. For the
# hypothesis that no control unit had a positive effect, with 1,000 units,
# the set from 1.01 had power 0.576 and the set from 2.74 had power 0.100.
#
# Jake also decided on 2026-12-17 that the user gives the second share in a
# second argument, tied_share_highest. tied_share stays the share at the
# lowest y and sets the values of zeta for treated units only.
#
# The result of cmrss() holds s, the set for treated units, and s_control,
# the set for control units, and tied_share_highest. A set that cmrss() did
# not use is NULL: s with set = "control" and s_control with set = "treat".
# In CMRSS 0.3.0 s held the set used for control units, so code that reads
# s after set = "control" now stops and does not get a set that was not
# used. Two agents reviewed these tests on 2026-12-17 and both recommended
# the NULL.

# Catch the warnings about tied_share and drop the warning about tied
# outcomes, as tied_share_warnings() in helper-default-degrees.R does.
highest_share_warnings <- function(expr) {
  caught <- list()
  withCallingHandlers(
    expr,
    cmrss_tied_share_warning = function(cnd) {
      caught[[length(caught) + 1]] <<- cnd
      invokeRestart("muffleWarning")
    },
    cmrss_ties_warning = function(cnd) {
      invokeRestart("muffleWarning")
    }
  )
  caught
}

# 30 units, 15 treated. 18 units, 60 percent, share one outcome: the lowest
# (0) in y_low and the highest (0) in y_high = -y_low. y_cont has no ties:
# with it the limits and the p-values differ between the sets for shares
# of 0, 0.6 and 0.8, so a test can tell which set cmrss() used.
tied_cre <- function() {
  set.seed(301)
  d <- data.frame(z = sample(rep(c(1, 0), c(15, 15))))
  d$y_low <- sample(c(rep(0, 18), seq_len(12)))
  d$y_high <- -d$y_low
  d$y_cont <- round(rnorm(30) + d$z, 2)
  d
}

# Strata of 5, 12 and 13 units. Four of the five units of stratum a have
# that stratum's highest outcome.
tied_sre <- function() {
  set.seed(302)
  sizes <- c(5, 12, 13)
  d <- data.frame(site = factor(rep(c("a", "b", "c"), sizes)))
  d$z <- unlist(lapply(sizes, function(nb) {
    sample(rep(c(1, 0), c(ceiling(nb / 2), floor(nb / 2))))
  }))
  d$y <- rnorm(30) + 2 * d$z
  d$y[d$site == "a"] <- c(-11, -10, -10, -10, -10)
  d
}

test_that("for control units the share at the lowest y no longer raises the lowest zeta, and the share at the highest y does", {
  d <- tied_cre()
  # tied_share = 0.6 is the share at the lowest y. With set = "control"
  # cmrss() does not use it, says so, and starts the control units' set at
  # 1.01.
  expect_warning(
    fit <- highest_share_warnings(cmrss(y_low ~ z, data = d, set = "control",
                                        tied_share = 0.6, nperm = 200, tol = 0.1)),
    class = "cmrss_unused_share_warning")
  fit <- suppressWarnings(cmrss(y_low ~ z, data = d, set = "control",
                                tied_share = 0.6, nperm = 200, tol = 0.1))
  expect_identical(fit$s_control, CMRSS:::default_degrees(30))
  expect_identical(fit$s_control[1], 1.01)
  # cmrss() computed nothing for treated units, so it returns no set for them.
  expect_null(fit$s)
  # tied_share_highest = 0.6 is the share at the highest y, where -y is
  # lowest. It starts the control units' set at 1.48.
  fit <- suppressWarnings(cmrss(y_high ~ z, data = d, set = "control",
                                tied_share_highest = 0.6, nperm = 200, tol = 0.1))
  expect_identical(fit$s_control, CMRSS:::default_degrees(30, tied_share = 0.6))
  expect_equal(fit$s_control[1], 1.48)
  expect_null(fit$s)
  expect_identical(fit$tied_share_highest, 0.6)
  expect_identical(fit$tied_share, 0)
  # With set = "treat" the set for control units is the one not used.
  fit <- suppressWarnings(cmrss(y_low ~ z, data = d, set = "treat",
                                tied_share = 0.6, nperm = 200, tol = 0.1))
  expect_identical(fit$s, CMRSS:::default_degrees(30, tied_share = 0.6))
  expect_null(fit$s_control)
})

test_that("cmrss() warns when the user gives a share for the group that set leaves out", {
  d <- tied_cre()
  # In CMRSS 0.3.0 tied_share raised the lowest zeta for control units, and
  # the warning of 0.3.0 told the user to give it. A user who still gives
  # it with set = "control" gets other limits than 0.3.0 gave, and is told.
  expect_warning(
    highest_share_warnings(cmrss(y_cont ~ z, data = d, set = "control",
                                 tied_share = 0.6, nperm = 100, tol = 0.5)),
    "tied_share_highest", class = "cmrss_unused_share_warning")
  expect_warning(
    highest_share_warnings(cmrss(y_cont ~ z, data = d, set = "treat",
                                 tied_share_highest = 0.6, nperm = 100, tol = 0.5)),
    "tied_share", class = "cmrss_unused_share_warning")
  # With set = "all" cmrss() uses both shares.
  expect_no_warning(cmrss(y_cont ~ z, data = d, tied_share = 0.6,
                          tied_share_highest = 0.6, nperm = 100, tol = 0.5))
})

test_that("the limits and the p-value for control units are those of the set that starts at 1.48, not of the set that starts at 1.01", {
  d <- tied_cre()
  # Keep the original draws that distinguish these confidence limits.
  # test-fastRI-cre-results.R checks the same settings on fastRI draws.
  local_historical_cre_draws()
  run <- function(...) {
    set.seed(11)
    suppressWarnings(cmrss(y_cont ~ z, data = d, set = "control", quantile = 0.9,
                           nperm = 500, tol = 0.1, ...))
  }
  raised <- run(tied_share_highest = 0.6)
  by_hand <- run(s = CMRSS:::default_degrees(30, tied_share = 0.6))
  expect_identical(raised$bounds, by_hand$bounds)
  expect_identical(raised$test$p.value, by_hand$test$p.value)
  # The two sets give different limits on these outcomes, so the lines
  # above can fail.
  expect_false(identical(raised$bounds, run()$bounds))
  # The share at the lowest y changes nothing for control units.
  expect_identical(run(tied_share = 0.6)$bounds, run()$bounds)
})

test_that("an experiment and its mirror image get the same limits, the same p-value, and the same advice", {
  # The mirror image swaps the two groups and multiplies y by -1. A unit's
  # effect is the same number in both, and the control units of one are the
  # treated units of the other. The units at the highest y of one are at
  # the lowest y of the other, so the user gives the same 0.6 in
  # tied_share_highest for one and in tied_share for the other. This is the
  # point of the decision: cmrss() ranks the same numbers in both calls.
  d <- tied_cre()
  d$z_swapped <- 1 - d$z
  set.seed(12)
  control <- suppressWarnings(cmrss(y_high ~ z, data = d, set = "control",
                                    quantile = 0.9, tied_share_highest = 0.6,
                                    nperm = 500, tol = 0.1))
  set.seed(12)
  treated <- suppressWarnings(cmrss(y_low ~ z_swapped, data = d, set = "treat",
                                    quantile = 0.9, tied_share = 0.6,
                                    nperm = 500, tol = 0.1))
  expect_identical(control$s_control, treated$s)
  expect_identical(control$bounds, treated$bounds)
  expect_identical(control$test$p.value, treated$test$p.value)
  # Without the shares, the two calls warn with the same share and the same
  # lowest zeta. Only the end of the outcomes and the argument differ.
  for_control <- highest_share_warnings(cmrss(y_high ~ z, data = d, set = "control",
                                              nperm = 100, tol = 0.5))
  for_treated <- highest_share_warnings(cmrss(y_low ~ z_swapped, data = d, set = "treat",
                                              nperm = 100, tol = 0.5))
  expect_length(for_control, 1)
  expect_length(for_treated, 1)
  expect_match(conditionMessage(for_treated[[1]]),
               "lowest zeta of 1.48, which had more power in our simulations. To use it, call cmrss() with tied_share = 0.6.",
               fixed = TRUE)
  expect_match(conditionMessage(for_control[[1]]),
               "lowest zeta of 1.48, which had more power in our simulations. To use it, call cmrss() with tied_share_highest = 0.6.",
               fixed = TRUE)
})

test_that("with set = 'all' the treated units get the set for tied_share and the control units get the set for tied_share_highest", {
  # set = "all" computes limits for the treated units and for the control
  # units, each at alpha / 2, and sorts them together. The two calls after
  # the second set.seed() draw the same assignments in the same order as
  # the one call with set = "all" does.
  d <- tied_cre()
  # Keep the original draws that distinguish these confidence limits.
  # test-fastRI-cre-results.R checks the same settings on fastRI draws.
  local_historical_cre_draws()
  both <- function(...) {
    set.seed(13)
    suppressWarnings(cmrss(y_cont ~ z, data = d, alpha = 0.10, nperm = 300,
                           tol = 0.1, ...))
  }
  all_units <- both(tied_share = 0.6, tied_share_highest = 0.8)
  expect_identical(all_units$s, CMRSS:::default_degrees(30, tied_share = 0.6))
  expect_identical(all_units$s_control, CMRSS:::default_degrees(30, tied_share = 0.8))
  set.seed(13)
  treated <- suppressWarnings(cmrss(y_cont ~ z, data = d, set = "treat",
                                    tied_share = 0.6, alpha = 0.05,
                                    nperm = 300, tol = 0.1))
  control <- suppressWarnings(cmrss(y_cont ~ z, data = d, set = "control",
                                    tied_share_highest = 0.8, alpha = 0.05,
                                    nperm = 300, tol = 0.1))
  expect_identical(all_units$bounds$lower,
                   sort(c(treated$bounds$lower, control$bounds$lower)))
  # On these outcomes the limits change when either group gets the other
  # group's set or the set from 1.01, so the identity above can fail.
  expect_false(identical(all_units$bounds$lower,
                         both(tied_share = 0.6, tied_share_highest = 0.6)$bounds$lower))
  expect_false(identical(all_units$bounds$lower,
                         both(tied_share = 0.6)$bounds$lower))
  expect_false(identical(all_units$bounds$lower,
                         both(tied_share_highest = 0.8)$bounds$lower))
})

test_that("with set = 'all' the p-value doubles the smaller of a p-value for treated units from their set and one for control units from theirs", {
  d <- tied_cre()
  methods <- function(S) { lapply(CMRSS:::polynomial_methods(S, 30), `[[`, 1) }
  set.seed(14)
  fit <- suppressWarnings(cmrss(y_cont ~ z, data = d, quantile = 0.9, tied_share = 0.6,
                                tied_share_highest = 0.8, nperm = 300, tol = 1))
  # k = 0.9 * 30 = 27 of the 30 effects. cmrss() tests the treated
  # units and then the control units, so the direct calls draw the same
  # assignments in that order.
  set.seed(14)
  p_treated <- suppressWarnings(comb_p_val_cre(
    d$z, d$y_cont, k = 27, c = 0,
    methods(CMRSS:::default_degrees(30, tied_share = 0.6)), nperm = 300))
  p_control <- suppressWarnings(comb_p_val_cre(
    1 - d$z, -d$y_cont, k = 27, c = 0,
    methods(CMRSS:::default_degrees(30, tied_share = 0.8)), nperm = 300))
  expect_identical(fit$test$p.value, min(1, 2 * min(p_treated, p_control)))
  # The control units' p-value decides, and it differs between their set
  # and the treated units' set, so the identity above can fail.
  set.seed(14)
  one_set <- suppressWarnings(cmrss(y_cont ~ z, data = d, quantile = 0.9, tied_share = 0.6,
                                    tied_share_highest = 0.6, nperm = 300, tol = 1))
  expect_false(identical(fit$test$p.value, one_set$test$p.value))
})

test_that("cmrss() warns about the share at the highest y when it tests control units, and about the share at the lowest y when it tests treated units", {
  d <- tied_cre()
  # 60 percent of the units have the highest y. For control units the
  # warning gives that share, the lowest zeta for it, and the argument.
  sent <- highest_share_warnings(cmrss(y_high ~ z, data = d, set = "control",
                                       nperm = 200, tol = 0.1))
  expect_length(sent, 1)
  text <- conditionMessage(sent[[1]])
  expect_match(text, "60 percent of the units have the highest outcome", fixed = TRUE)
  expect_match(text, "1.48", fixed = TRUE)
  expect_match(text, "tied_share_highest = 0.6. This 0.6 comes from the observed outcomes.",
               fixed = TRUE)
  # The condition for the level is about the end where the units are tied.
  expect_match(text, "onto or off the highest outcome", fixed = TRUE)
  expect_no_match(text, "lowest outcome", fixed = TRUE)
  # For treated units cmrss() ranks y, and no units tie at the lowest y.
  sent <- highest_share_warnings(cmrss(y_high ~ z, data = d, set = "treat",
                                       nperm = 200, tol = 0.1))
  expect_length(sent, 0)
  # 60 percent of the units have the lowest y. That share does not bear on
  # the control units, so set = "control" gives no warning. CMRSS 0.3.0
  # gave one.
  sent <- highest_share_warnings(cmrss(y_low ~ z, data = d, set = "control",
                                       nperm = 200, tol = 0.1))
  expect_length(sent, 0)
  # A user who gives tied_share_highest has chosen the share, even 0.
  sent <- highest_share_warnings(cmrss(y_high ~ z, data = d, set = "control",
                                       tied_share_highest = 0, nperm = 200, tol = 0.1))
  expect_length(sent, 0)
  # Stephenson scores and values of zeta from the user have no default set
  # to raise.
  sent <- highest_share_warnings(cmrss(y_high ~ z, data = d, set = "control",
                                       scores = "stephenson", nperm = 200, tol = 0.1))
  expect_length(sent, 0)
})

test_that("the warning about the share at the lowest y keeps the wording that Jake approved for CMRSS 0.3.0", {
  d <- tied_cre()
  sent <- highest_share_warnings(cmrss(y_low ~ z, data = d, set = "treat",
                                       nperm = 100, tol = 0.5))
  expect_length(sent, 1)
  expect_identical(conditionMessage(sent[[1]]), paste(
    "60 percent of the units have the lowest outcome. cmrss() used values",
    "of zeta that start at 1.01. For such a share we recommend a lowest",
    "zeta of 1.48, which had more power in our simulations. To use it, call",
    "cmrss() with tied_share = 0.6. This 0.6 comes from the observed",
    "outcomes. With such a tied_share, we have proved",
    "P(p <= alpha) <= alpha only if treatment moves no unit onto or off the",
    "lowest outcome. Otherwise P(p <= alpha) can be above alpha. See the",
    "section 'Choosing s' of ?cmrss."))
  # The same holds with the default set = "all" when no units tie at the
  # highest y.
  both <- highest_share_warnings(cmrss(y_low ~ z, data = d, nperm = 100, tol = 0.5))
  expect_length(both, 1)
  expect_identical(conditionMessage(both[[1]]), conditionMessage(sent[[1]]))
})

test_that("with set = 'all' and ties at both ends cmrss() gives one warning that offers both arguments", {
  # 12 of 30 units have the lowest y and 15 have the highest, so both
  # shares, 0.4 and 0.5, are above 0.375.
  d <- tied_cre()
  set.seed(303)
  d$y_both <- sample(c(rep(0, 12), 1, 2, 3, rep(4, 15)))
  sent <- highest_share_warnings(cmrss(y_both ~ z, data = d, nperm = 200, tol = 0.1))
  expect_length(sent, 1)
  text <- conditionMessage(sent[[1]])
  expect_match(text, "tied_share = 0.4", fixed = TRUE)
  expect_match(text, "tied_share_highest = 0.5", fixed = TRUE)
  expect_match(text, "the lowest or the highest outcome", fixed = TRUE)
  # With tied_share given, the warning is about the control units alone.
  sent <- highest_share_warnings(cmrss(y_both ~ z, data = d, tied_share = 0.4,
                                       nperm = 200, tol = 0.1))
  expect_length(sent, 1)
  text <- conditionMessage(sent[[1]])
  expect_match(text, "tied_share_highest = 0.5", fixed = TRUE)
  expect_no_match(text, "tied_share = 0.4", fixed = TRUE)
  # With tied_share_highest given, the warning is about the treated units
  # alone.
  sent <- highest_share_warnings(cmrss(y_both ~ z, data = d, tied_share_highest = 0.5,
                                       nperm = 200, tol = 0.1))
  expect_length(sent, 1)
  text <- conditionMessage(sent[[1]])
  expect_match(text, "tied_share = 0.4", fixed = TRUE)
  expect_no_match(text, "tied_share_highest", fixed = TRUE)
})

test_that("in a stratified experiment each stratum's share at its highest y sets that stratum's set for control units", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  d <- tied_sre()
  sizes <- c(5, 12, 13)
  run <- function(...) {
    set.seed(5)
    cmrss(y ~ z | site, data = d, set = "control", nperm = 100, tol = 0.1,
          opt.method = "ILP_highs", ...)
  }
  sent <- highest_share_warnings(fit <- run())
  expect_length(sent, 1)
  text <- conditionMessage(sent[[1]])
  expect_match(text, "80 percent of the units of block a have their block's highest outcome",
               fixed = TRUE)
  expect_match(text, "tied_share_highest = c(a = 0.8, b = 0, c = 0)", fixed = TRUE)
  expect_no_match(text, "lowest outcome", fixed = TRUE)
  expect_identical(fit$s_control, CMRSS:::default_degrees_strata(sizes))
  sent <- highest_share_warnings(raised <- run(tied_share_highest = c(a = 0.8, b = 0, c = 0)))
  expect_length(sent, 0)
  raised_sets <- CMRSS:::default_degrees_strata(sizes, tied_share = c(0.8, 0, 0))
  expect_identical(raised$s_control, raised_sets)
  expect_null(raised$s)
  # The limits are those of the raised sets, which differ on these data
  # from the limits of the sets that start at 1.01.
  set.seed(5)
  by_hand <- suppressWarnings(com_block_conf_quant_larger(
    d$z, d$y, d$site, set = "control",
    methods.list.all = CMRSS:::polynomial_methods_sets(raised_sets),
    opt.method = "ILP_highs", null.max = 100, tol = 0.1, alpha = 0.05))
  expect_identical(raised$bounds$lower, by_hand)
  expect_false(identical(raised$bounds$lower, fit$bounds$lower))
})

test_that("in a stratified experiment set = 'all' gives each group its own sets", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  d <- tied_sre()
  shares <- c(a = 0.8, b = 0, c = 0)
  run <- function(set, alpha, ...) {
    suppressWarnings(cmrss(y ~ z | site, data = d, set = set, alpha = alpha,
                           nperm = 100, tol = 0.1, opt.method = "ILP_highs", ...))
  }
  set.seed(6)
  all_units <- run("all", 0.10, tied_share_highest = shares)
  set.seed(6)
  treated <- run("treat", 0.05)
  control <- run("control", 0.05, tied_share_highest = shares)
  expect_identical(all_units$bounds$lower,
                   sort(c(treated$bounds$lower, control$bounds$lower)))
  expect_identical(all_units$s, treated$s)
  expect_identical(all_units$s_control, control$s_control)
  set.seed(6)
  expect_false(identical(all_units$bounds$lower, run("all", 0.10)$bounds$lower))
})

test_that("values of zeta that the user gives are used for both groups, whatever tied_share_highest is", {
  d <- tied_cre()
  run <- function(...) {
    set.seed(15)
    cmrss(y_high ~ z, data = d, s = c(2, 6), nperm = 200, tol = 0.1, ...)
  }
  sent <- highest_share_warnings(fit <- run())
  expect_length(sent, 0)
  expect_identical(fit$s, c(2, 6))
  expect_identical(fit$s_control, c(2, 6))
  with_share <- suppressWarnings(run(tied_share_highest = 0.6))
  expect_identical(with_share$s_control, c(2, 6))
  expect_identical(with_share$bounds, fit$bounds)
})

test_that("cmrss() stops when tied_share_highest is not a number from 0 to 1, has the wrong length, or has names that are not the block labels", {
  # The message has to say what tied_share_highest must be. R's own
  # "unused argument (tied_share_highest = 1.2)" must not pass this test.
  d <- tied_cre()
  d$y <- seq_len(30)
  stops <- function(b) {
    expect_error(cmrss(y ~ z, data = d, set = "control", tied_share_highest = b,
                       nperm = 50, tol = 0.5),
                 "tied_share_highest must", fixed = TRUE)
  }
  stops(1.2)
  stops(-0.1)
  stops(NA_real_)
  stops("0.6")
  stops(c(0.6, 0.6))
  skip_if_not(solver_available("highs"), "HiGHS not available")
  b <- tied_sre()
  stops_strata <- function(share) {
    expect_error(suppressWarnings(cmrss(y ~ z | site, data = b, set = "control",
                                        tied_share_highest = share, nperm = 50,
                                        tol = 0.5, opt.method = "ILP_highs")),
                 "tied_share_highest must", fixed = TRUE)
  }
  stops_strata(c(0.8, 0))
  stops_strata(c(a = 0.8, b = 0, d = 0))
  stops_strata(c(a = 0.8, a = 0, c = 0))
})

test_that("print() gives the control units' values of zeta when they are the ones used or differ from the treated units'", {
  d <- tied_cre()
  fit <- suppressWarnings(cmrss(y_high ~ z, data = d, tied_share_highest = 0.6,
                                nperm = 200, tol = 0.1))
  out <- paste(capture.output(print(fit)), collapse = " ")
  expect_match(out, "from 1.01 to 15", fixed = TRUE)
  expect_match(out, "control units", fixed = TRUE)
  expect_match(out, "from 1.48 to 15", fixed = TRUE)
  expect_match(out, "tied_share_highest is 0.6", fixed = TRUE)
  # With set = "control" the only set is the control units'.
  fit <- suppressWarnings(cmrss(y_high ~ z, data = d, set = "control",
                                tied_share_highest = 0.6, nperm = 200, tol = 0.1))
  out <- paste(capture.output(print(fit)), collapse = " ")
  expect_match(out, "from 1.48 to 15", fixed = TRUE)
  expect_match(out, "tied_share_highest is 0.6", fixed = TRUE)
  expect_no_match(out, "from 1.01", fixed = TRUE)
  # With one set for both groups print() is as in CMRSS 0.3.0.
  fit <- suppressWarnings(cmrss(y_cont ~ z, data = d, nperm = 200, tol = 0.1))
  out <- capture.output(print(fit))
  expect_identical(out[2], "Polynomial scores with 6 values of zeta from 1.01 to 15: 1.01, 1.5, 2.45, 4.3, 7.92, 15")
  expect_no_match(paste(out, collapse = " "), "control units", fixed = TRUE)
})
