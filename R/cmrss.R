#' Inference about quantiles of individual treatment effects from a formula
#'
#' `cmrss()` reads an experiment from a formula and a data frame and returns
#' lower confidence bounds for the sorted individual treatment effects, and,
#' when `quantile` is given, a p-value for the hypothesis that one of those
#' effects is at most `c`. It builds the rank statistics, converts a
#' proportion into the `k` each underlying function expects, and calls
#' [com_conf_quant_larger_cre()] and [comb_p_val_cre()] for a completely
#' randomized experiment or [com_block_conf_quant_larger()] and
#' [pval_comb_block()] for a block-randomized one.
#'
#' @param formula `outcome ~ treatment` for a completely randomized
#'   experiment, or `outcome ~ treatment | block` for a block-randomized one.
#'   The treatment must be coded 0/1 or `TRUE`/`FALSE`. Writing `-outcome`
#'   on the left multiplies every outcome by -1, which turns the
#'   lower bounds into upper bounds on the original effects: the way to ask
#'   whether anyone could have been harmed.
#' @param data A data frame holding the variables in `formula`.
#' @param quantile Optional proportion above 0 and at most 1. For `M` units
#'   in `set`, `cmrss()` tests whether the `k`-th smallest effect is at most
#'   `c`. It uses the first rank `k` with `k / M >= quantile` and reports
#'   it in `test$k`. For example, with 164 treated units, `quantile = 0.9`
#'   and `set = "treat"` give rank 148 because `147/164 < 0.9 < 148/164`.
#'   A proportion copied from `bounds$proportion` selects its own row.
#'   A positive proportion below `1 / M` selects the smallest effect.
#'   `quantile = 1` selects the largest. With `-outcome` on the left and
#'   `c = 0`, that tests the hypothesis that no unit in `set` was harmed.
#' @param c The threshold in the tested hypothesis, and the value against
#'   which `print()` counts bounds.
#' @param set Which units' effects to bound: `"treat"`, `"control"`, or
#'   `"all"`.
#' @param scores `"polynomial"` (the default) or `"stephenson"`. A
#'   polynomial score with parameter s gives the unit at rank r, counting
#'   from the smallest outcome, the score (r/(n + 1))^(s - 1). The paper
#'   behind this package writes this parameter zeta. A Stephenson score with
#'   parameter s gives the unit the score choose(r - 1, s - 1). In a
#'   block-randomized experiment both are computed within each block, with
#'   that block's size as n. With the same s the two scores are close
#'   whenever r is much larger than s; see the section "Choosing s".
#' @param s Score parameters, one rank statistic per value; the test
#'   combines them. They are zeta for polynomial scores and s for Stephenson
#'   scores. The default depends on the design and is described in the
#'   section "Choosing s" below. With polynomial scores in a
#'   block-randomized experiment the default is a list with one set of
#'   values of zeta for each block. Values that the user gives are used in
#'   every block. With Stephenson scores, an s above a block's size is
#'   lowered to that size. Polynomial scores are never 0 and need no change.
#' @param tied_share With the default polynomial scores, the share b of the
#'   units at the lowest outcome that sets the lowest value of zeta for
#'   effects among treated units: one
#'   number from 0 to 1, or, in a block-randomized experiment, one number
#'   for each block, with the block labels as names, or without names in
#'   the order of the levels of the block when it is a factor and of its
#'   sorted labels otherwise. The default, `NULL`, starts every set at 1.01.
#'   `cmrss()` does not compute b from the outcomes. It warns, with a
#'   warning of class `"cmrss_tied_share_warning"`, when the observed share
#'   would raise the lowest value of zeta, and the warning gives the value
#'   to copy. See the section "Choosing s" for when the test keeps its
#'   level with a b taken from the observed outcomes. `tied_share` is not
#'   used when `s` is given, with `scores = "stephenson"`, or with
#'   `set = "control"`.
#' @param tied_share_highest The share of the units at the highest outcome,
#'   given in the same form as `tied_share`. It sets the lowest value of
#'   zeta for effects among control units, as `tied_share` does for effects
#'   among treated units, because for control units `cmrss()` ranks the
#'   outcomes multiplied by -1. `cmrss()` warns in the same way when the
#'   observed share at the highest outcome would raise that lowest value.
#'   `tied_share_highest` is not used when `s` is given, with
#'   `scores = "stephenson"`, or with `set = "treat"`. `cmrss()` warns, with
#'   a warning of class `"cmrss_unused_share_warning"`, when the user gives
#'   `tied_share` with `set = "control"` or `tied_share_highest` with
#'   `set = "treat"`.
#' @param alpha One minus the confidence level. With
#'   `scores = "stephenson"` it also enters the default `s`.
#' @param nperm Number of simulated random assignments used to approximate
#'   the randomization distribution. CMRSS uses fastRI's `"cpp_rule"`
#'   sampler for complete randomization and `"cpp_pairs"` for blocked
#'   experiments. Both require R's default `sample.kind = "Rejection"`
#'   for random draws. See [assign_CRE()] and [assign_block()].
#' @param tol Precision of the confidence bounds.
#' @param opt.method Solver for block-randomized experiments; see
#'   [pval_comb_block()].
#'
#' @return An object of class `"cmrss"`: a list with `bounds`, a data frame
#'   with one row per sorted effect in `set` (columns `k`, `proportion`,
#'   `lower`), `test` (when `quantile` is given: `k`, `c`, `p.value`), and
#'   the settings used. Among them `s` holds the values of zeta or s used
#'   for effects among treated units, a list with one set for each block
#'   when the default polynomial scores are used in a block-randomized
#'   experiment. `s_control` holds the values used for effects among control
#'   units. `s` is `NULL` with `set = "control"` and `s_control` is `NULL`
#'   with `set = "treat"`, because `cmrss()` then computes nothing for that
#'   group. `tied_share` and `tied_share_highest` hold the shares for each
#'   block: the arguments, or 0 in every block when an argument is `NULL`.
#'
#' @examples
#' data(electric_teachers)
#' # Completely randomized analysis, ignoring sites; few permutations so the
#' # example runs quickly. The outcome has many ties, so a warning is given.
#' fit <- cmrss(gain ~ TxAny, data = electric_teachers, set = "treat",
#'              nperm = 500, tol = 0.1)
#' fit
#' head(fit$bounds)
#'
#' # Could anyone have been harmed? Effects on -gain are minus the effects
#' # on gain, so a lower bound above 0 here means some teachers lost.
#' harm <- cmrss(-gain ~ TxAny, data = electric_teachers, set = "all",
#'               nperm = 500, tol = 0.1)
#' sum(harm$bounds$lower > 0)
#'
#' \donttest{
#' # Block-randomized by site (needs the highs package)
#' if (requireNamespace("highs", quietly = TRUE)) {
#'   cmrss(gain ~ TxAny | Site, data = electric_teachers, set = "treat",
#'         nperm = 500, opt.method = "ILP_highs")
#' }
#' }
#'
#' @seealso [com_conf_quant_larger_cre()], [com_block_conf_quant_larger()]
#' @export
cmrss <- function(formula, data, quantile = NULL, c = 0, set = "all",
                  scores = c("polynomial", "stephenson"), s = NULL,
                  tied_share = NULL, tied_share_highest = NULL,
                  alpha = 0.05, nperm = 10^4, tol = 0.01,
                  opt.method = "ILP_auto") {
  set <- match.arg(set, c("all", "treat", "control"))
  scores <- match.arg(scores)
  d <- parse_cmrss_formula(formula, data)
  y <- d$y; z <- d$z; block <- d$block
  n <- length(y); m <- sum(z)

  if (!is.null(quantile) &&
      (!is.numeric(quantile) || length(quantile) != 1L ||
       quantile <= 0 || quantile > 1)) {
    stop("quantile must be a single proportion above 0 and at most 1.")
  }

  # One warning per call: check here, then muffle the same warning from the
  # functions cmrss() calls.
  check_outcome_ties(y)
  quietly <- function(expr) {
    withCallingHandlers(expr, cmrss_ties_warning = function(w) {
      invokeRestart("muffleWarning")
    })
  }

  nb <- if (is.null(block)) n else as.vector(table(block))
  # The share b of the units at the lowest outcome, within each block, sets
  # the lowest default value of zeta for treated units (R/cmrss_scores.R).
  # For control units cmrss() ranks -y, so their b is the share at the
  # highest outcome (R/cmrss_two_sets.R). cmrss() uses the shares that the
  # user gives and does not compute them from the outcomes. It warns when
  # the outcomes suggest that the user set one (R/cmrss_tied_share.R).
  labels <- if (is.null(block)) { NULL } else { levels(block) }
  blocked <- !is.null(block)
  given_lowest <- !is.null(tied_share)
  given_highest <- !is.null(tied_share_highest)
  tied_share <- tied_share_for_blocks(tied_share, nb, labels)
  tied_share_highest <- tied_share_for_blocks(tied_share_highest, nb, labels,
                                              name = "tied_share_highest")
  # print() explains a default set that starts above 1.01.
  default_s <- is.null(s)
  if (default_s && scores == "polynomial") {
    groups <- if (blocked) { block } else { rep(1, n) }
    # Each share bears on one group, so the warning is about the groups in
    # `set` whose share the user did not give.
    warn_tied_share(y, groups, nb, labels,
                    lowest = set != "control" && !given_lowest,
                    highest = set != "treat" && !given_highest)
  }
  warn_unused_share(set, given_lowest, given_highest)
  s_treated <- cmrss_score_parameters(s, tied_share, scores, n, m, alpha, nb, blocked)
  s_control <- cmrss_score_parameters(s, tied_share_highest, scores, n, m, alpha,
                                      nb, blocked)
  ml <- cmrss_methods(s_treated, scores, nb, blocked)
  ml_control <- cmrss_methods(s_control, scores, nb, blocked)

  # The test comes before the bounds so that a caller who sets a seed gets
  # the same p-value as a direct call to the underlying function.
  test <- NULL
  if (!is.null(quantile)) {
    test <- cmrss_test(y, z, block, quantile, c, set, ml, ml_control, nperm,
                       opt.method, quietly)
  }

  # Limits for the effects among one group, from that group's statistics.
  limits <- function(group, methods, level) {
    if (blocked) {
      com_block_conf_quant_larger(z, y, block, set = group,
                                  methods.list.all = methods,
                                  opt.method = opt.method, null.max = nperm,
                                  tol = tol, alpha = level)
    } else {
      com_conf_quant_larger_cre(z, y, methods, nperm = nperm, set = group,
                                alpha = level, tol = tol)
    }
  }
  # For set = "all" the lower-level functions compute the treated units'
  # limits and then the control units', each at alpha / 2, from one list of
  # statistics, and sort them together. cmrss() does the same steps in the
  # same order with a list for each group, so with equal lists it draws
  # the same assignments and returns the same limits as those functions.
  lower <- quietly(switch(set,
    treat = limits("treat", ml, alpha),
    control = limits("control", ml_control, alpha),
    all = sort(c(limits("treat", ml, alpha / 2),
                 limits("control", ml_control, alpha / 2)))
  ))
  size <- length(lower)

  structure(list(
    bounds = data.frame(k = seq_len(size), proportion = seq_len(size) / size,
                        lower = lower),
    test = test, set = set, scores = scores,
    # A set that cmrss() did not use is NULL, so that code which reads it
    # stops and does not go on with values that gave none of the results.
    s = if (set == "control") { NULL } else { s_treated },
    s_control = if (set == "treat") { NULL } else { s_control },
    c = c, alpha = alpha,
    nperm = nperm, n = n, m = m, blocked = blocked,
    block_sizes = nb, tied_share = tied_share,
    tied_share_highest = tied_share_highest, default_s = default_s,
    block_names = if (is.null(block)) { NULL } else { levels(block) },
    outcome = paste(deparse(formula[[2]]), collapse = " "), call = match.call()
  ), class = "cmrss")
}

# Read outcome, treatment and optional block from `y ~ z` or `y ~ z | b`.
parse_cmrss_formula <- function(formula, data) {
  env <- environment(formula)
  rhs <- formula[[3]]
  block_expr <- NULL
  if (is.call(rhs) && identical(rhs[[1]], as.name("|"))) {
    block_expr <- rhs[[3]]
    rhs <- rhs[[2]]
  }
  y <- eval(formula[[2]], data, env)
  z <- eval(rhs, data, env)
  block <- if (is.null(block_expr)) NULL else eval(block_expr, data, env)

  missing <- is.na(y) | is.na(z)
  if (!is.null(block)) missing <- missing | is.na(block)
  if (any(missing)) {
    stop(sprintf(paste0(
      "%d rows have missing values in the outcome, treatment or block. ",
      "Remove them, or impute them, before calling cmrss()."), sum(missing)))
  }
  if (is.logical(z)) z <- as.numeric(z)
  if (!is.numeric(z) || !all(z %in% c(0, 1))) {
    stop("The treatment must be coded 0 and 1, or TRUE and FALSE.")
  }
  if (!is.numeric(y)) stop("The outcome must be numeric.")
  if (!is.null(block)) {
    # Drop unused levels as before. An observed NA level has a valid
    # factor code and must still contribute to the ranks and draws.
    block <- droplevels(block_factor(block))
  }
  list(y = as.numeric(y), z = as.numeric(z), block = block)
}

# p-value for H: the k-th smallest effect in `set` is at most c, with k set
# by `quantile`. Each underlying function counts k its own way:
# comb_p_val_cre over all n units, pval_comb_block over the treated only.
cmrss_test <- function(y, z, block, quantile, c, set, ml, ml_control, nperm,
                       opt.method, quietly) {
  n <- length(y)
  # Count ranks among units coded 1 in zz. If the hypothesis places
  # no restriction on their effects, the group p-value is 1.
  one_side <- function(zz, yy, k_treated, ml) {
    m <- sum(zz)
    if (k_treated < 1) return(1)
    quietly(if (is.null(block)) {
      comb_p_val_cre(zz, yy, k = n - m + k_treated, c = c, ml, nperm = nperm)
    } else {
      pval_comb_block(zz, yy, k = k_treated, c = c, block, ml,
                      null.max = nperm, opt.method = opt.method,
                      statistic = FALSE)
    })
  }
  size <- switch(set, treat = sum(z), control = n - sum(z), all = n)
  if (size == 0) {
    stop("Cannot test a quantile of an empty group.")
  }
  # Compare the proportions as reported in bounds. Multiplication can
  # round two requests on opposite sides of a rank to the same number.
  k <- match(TRUE, seq_len(size) / size >= as.numeric(quantile))
  p <- switch(set,
    treat = one_side(z, y, k, ml),
    control = one_side(1 - z, -y, k, ml_control),
    # If at most n - k effects exceed c, neither group can have more.
    # Apply the Bonferroni correction to the two group tests.
    all = min(1, 2 * min(one_side(z, y, k - (n - sum(z)), ml),
                         one_side(1 - z, -y, k - sum(z), ml_control)))
  )
  # Keep names and dimensions on the reported double, including when
  # a researcher passes one cell of a table as the requested quantile.
  reported_k <- quantile
  reported_k[] <- as.double(k)
  list(k = reported_k, c = c, p.value = p)
}
