# Changelog

## CMRSS 0.3.1

### New argument `tied_share_highest` of `cmrss()`

- [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  has a new argument, `tied_share_highest`: the share of the units at
  the highest outcome. It sets the lowest default value of zeta for
  effects among control units, as `tied_share`, the share at the lowest
  outcome, does for effects among treated units. For control units
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  ranks the outcomes multiplied by -1, so the units tied at the lowest
  value of what it ranks are the units at the highest outcome.

- **This changes results for a user who gave `tied_share`.** In 0.3.0
  `tied_share` set the values of zeta for both groups. It now sets them
  for treated units only. For control units the values of zeta now start
  at 1.01 unless the user gives `tied_share_highest`. This changes the
  limits and the p-value with `set = "control"`. With `set = "all"` it
  changes the control units’ limits and the p-value. Results with
  neither share given are the same as in 0.3.0.

- With `set = "control"`,
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  warns about units tied at the highest outcome and no longer about
  units tied at the lowest. With `set = "all"` it gives one warning,
  about either end or both.

- [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  does not use `tied_share` with `set = "control"`, and it does not use
  `tied_share_highest` with `set = "treat"`. A user who gives one of
  them in such a call gets a warning of class
  `"cmrss_unused_share_warning"`.

- The result of
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  has `s`, the values of zeta used for treated units, and the new
  `s_control`, the values used for control units, and
  `tied_share_highest`. `s` is `NULL` with `set = "control"`, where
  0.3.0 returned the control units’ values in it. `s_control` is `NULL`
  with `set = "treat"`.

- [`print()`](https://rdrr.io/r/base/print.html) reports the two sets
  under the names of their groups when they differ.

## CMRSS 0.3.0

### Confidence limits are now exact

- [`com_block_conf_quant_larger()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_block_conf_quant_larger.md)
  and
  [`com_block_conf_quant_larger_trt()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_block_conf_quant_larger_trt.md)
  locate each limit by binary search over the thresholds at which the
  combined statistic can change, rather than by
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html) followed by a walk
  in steps of `tol`. The statistic is a step function of the threshold
  `c` whose jumps occur only at the within-block differences `Y_i - Y_j`
  between a treated unit `i` and a control unit `j`, so the limit is one
  of those differences and can be found exactly.

- **This moves published numbers.** Limits shift by less than `tol` and
  always downward, because the old search could stop above the true
  infimum and so exclude thresholds the test does not reject. On the
  test design the four finite limits moved by -0.016, -0.038, -0.039,
  and -0.044 at `tol = 0.05`. Intervals are therefore slightly wider,
  and `tol` no longer affects the answer.

- New internal helpers in `R/breakpoints.R`:
  [`min_stat_breakpoints()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat_breakpoints.md),
  [`interval_probes()`](https://bowers-illinois-edu.github.io/CMRSS/reference/interval_probes.md),
  [`binary_search_first()`](https://bowers-illinois-edu.github.io/CMRSS/reference/binary_search_first.md),
  [`search_limit()`](https://bowers-illinois-edu.github.io/CMRSS/reference/search_limit.md),
  and
  [`memoize_on_threshold()`](https://bowers-illinois-edu.github.io/CMRSS/reference/memoize_on_threshold.md).

- The search evaluates the statistic strictly between breakpoints, never
  at one. At a breakpoint `Y_i - c` equals `Y_j` and
  `ties.method = "first"` resolves the tie by input order, so the value
  there follows unit ordering rather than the data. Keeping evaluations
  inside the intervals removes that dependence and leaves the search
  unaffected by PLAN item 2A.

- Coefficient matrices are cached on the threshold, since they do not
  depend on the quantile index while the optimization that consumes them
  does.

## CMRSS 0.2.27

### Faster

- [`com_block_conf_quant_larger()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_block_conf_quant_larger.md),
  and
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  for a block-randomized experiment, return the same confidence limits
  and solve fewer optimization problems. For each limit CMRSS solves one
  problem at the lowest value of c that it searches and one at the
  highest. Through 0.2.26 it solved both again when the search began.
  With `electric_teachers` and 10,000 draws the limits took about 10
  percent less time. With 1,000,000 draws we measured no saving, because
  drawing the assignments takes most of the time.

## CMRSS 0.2.26

### Faster

- [`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md),
  and
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  for a completely randomized experiment, compute the confidence limits
  faster and return the same limits. With 500 units and 10,000
  assignments per call, the combined test and all 500 limits took 2.0
  seconds where 0.2.25 took 9.8 with four Stephenson scores, and 8.6
  seconds where 0.2.25 took 16.4 with the default polynomial scores.
  CMRSS now computes the test once at each end of the range it searches,
  sorts the treated outcomes once, and ranks the units once for all the
  scores.
- For Stephenson scores two steps are now in C++. CMRSS has compiled
  code for the first time, so installing it from GitHub needs a C++
  compiler: Xcode’s command line tools on a Mac, or Rtools on Windows.

### Changed

- When the user gives no `s`,
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  with polynomial scores now combines values of zeta from 1.01 to n / 2,
  with the ratio of successive values of 2 zeta - 1 at most 2.24. In a
  block-randomized experiment each block has its own set, from 1.01 to
  the number of units in the block. With matched pairs
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  uses zeta = 2 alone. Through 0.2.25 the default was three values, the
  same in every block. A call that gives no `s` can therefore return a
  different p-value and different limits. See “Choosing s” in
  [`?cmrss`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md).
- [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  has a new argument, `tied_share`, for outcomes in which many units
  share the lowest value. It sets the lowest zeta of the default set.
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  warns when the observed share would raise that lowest zeta.

## CMRSS 0.2.25

### Fixed

- In completely randomized experiments CMRSS now compares test
  statistics with polynomial scores without rounding error at any degree
  with at most three decimals. Through 0.2.24, at a degree that was not
  a whole number, CMRSS added the scores in R’s rounded arithmetic and
  counted two statistics within 1e-9 of each other as tied. With 60
  units, outcomes 1 to 60, the units of ranks 11 and 60 treated, degree
  15.501, and every assignment listed,
  [`pval_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_cre.md)
  returned 65/1770 where the p-value without rounding error is 55/1770.
- When few units are treated at a large degree, two test statistics can
  differ by less than 1e-286 of their size. CMRSS now sorts the drawn
  statistics by an approximate value with a proven error bound. Where
  the bound cannot decide a comparison, CMRSS compares the two
  assignments on the units treated in one and not the other, with
  whole-number arithmetic from the gmp package. Sums equal without
  rounding are recognized by Besicovitch (1940, J. London Math. Soc. 15:
  3-6, Corollary 1).
- At a whole-number degree, 0.2.24 stored each rank’s score in full,
  about 20 GB at n = 100,000 and degree 50,000. That case now goes
  through the same method.
- Scores supplied through `score` are read as the decimals R prints with
  15 significant digits, so 0.8 is 8/10. CMRSS adds them without
  rounding error.
- The change reaches
  [`pval_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_cre.md),
  [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md),
  [`comb_null_dist_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_null_dist_cre.md),
  and the confidence limits of
  [`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md).

### Changed

- A polynomial degree with more than three decimals now stops with an
  error.
- gmp moved from Suggests to Imports.

### Not changed

- Null statistics supplied through `stat.null` or `stat.null.mult` still
  count values within 1e-9 of each other as tied.
- Stratified experiments.

## CMRSS 0.2.24

### Fixed

- In completely randomized experiments CMRSS now adds rank scores as
  whole numbers and compares the sums with no tolerance. Since 0.2.21
  two test statistics within 1e-9 of each other counted as equal. Two
  statistics that truly differ can be that close, and the p-value was
  then too large. With 60 units, outcomes 1 to 60, Stephenson scores
  with s = 10, the units of ranks 11 and 60 treated, and every
  assignment listed,
  [`pval_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_cre.md)
  returned 75/1770 where adding the scores without rounding gives
  65/1770. With polynomial scores of degree 10 and the units of ranks 6
  and 60 treated it returned 78/1770 where adding the scores without
  rounding gives 73/1770.
- The change covers every score that CMRSS builds from a specification
  such as `list(name = "Stephenson", s = 10)`: Wilcoxon, Stephenson,
  Polynomial with a whole-number degree, TopCount, and Ramp, with or
  without `scale = TRUE`, `std = TRUE`, and `divide_by_top`. Each of
  these scores is a whole number divided by one positive number, and
  with `scale = TRUE` also shifted by one number. Every assignment has
  the same number of treated units, so the whole numbers give the same
  test.
- The change reaches
  [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md),
  [`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md),
  and
  [`comb_null_dist_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_null_dist_cre.md)
  when that function computes its own null distribution.
- A p-value changes only when two test statistics that differ are within
  1e-9 of each other. On the `electric_teachers` data, analysed as a
  completely randomized experiment with Stephenson scores at s = 2, 6,
  10, and 30 and 10,000 assignments, 0.2.23 and 0.2.24 return the same
  limits for every quantile.
- Four cases keep sums in R’s ordinary rounded numbers and the 1e-9
  rule: scores that a user supplies through `score`, null statistics
  that a user supplies through `stat.null.mult`, polynomial scores whose
  degree is not a whole number, and a `Z.perm` whose columns do not all
  have the same number of treated units as `Z`.
  [`null_dist()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist.md),
  [`null_dist_multiple()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist_multiple.md),
  and
  [`min_stat()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat.md)
  return what they returned before.
- From one seed CMRSS draws the same assignments as 0.2.23 did, because
  it still calls `sample.int(n, m)` once for each assignment.
- Stratified experiments are not changed. There the smallest value of
  the statistic comes from a solver that works in rounded numbers.

### Changed

- The whole-number arithmetic is RIQITE’s (`whole_scores()`,
  `whole_power()`, `whole_sums()`, `whole_compare()`, `whole_order()`,
  and a [`c()`](https://rdrr.io/r/base/c.html) method). Those functions
  are not yet in the `main` branch of `li-xinran/RIQITE`. Pull request 2
  there asks its maintainers to merge all of them but `whole_power()`
  and the [`c()`](https://rdrr.io/r/base/c.html) method. So CMRSS
  installs RIQITE from `jwbowers/RIQITE` for now. Every call that CMRSS
  makes to those functions is in the new file `R/whole_sums.R`.
- gmp is under `Suggests`. The new tests compute their reference
  p-values with it and skip themselves where it is not installed.

## CMRSS 0.2.23

### Added

- Two rank scores that look at the top j ranks alone, specified like the
  others by name: `list(name = "TopCount", j = 3)` is 1 at the top three
  ranks and 0 below, so the rank sum over the treated units is the
  number of treated units among the top three ranks (hypergeometric
  under no effect); `list(name = "Ramp", j = 4)` is 0 below rank n - 4
  and 1/4, 2/4, 3/4, 1 at the top four. Both are nondecreasing, so the
  worst case over the exempt units and every function that builds scores
  by name
  ([`null_dist()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist.md),
  [`min_stat()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat.md),
  [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md),
  the stratified test) take them without change. Written for the regret
  study of combined_stephenson_tests (README 8.12 there), which compares
  them with the polynomial scores at the same scales.
- [`rank_score()`](https://bowers-illinois-edu.github.io/CMRSS/reference/rank_score.md)
  now stops with a message that names the known scores when given a name
  it does not know, instead of failing on an undefined variable.

## CMRSS 0.2.22

### Fixed

- CMRSS 0.2.21 gave HiGHS finite bounds on the variable holding each
  statistic and on the variable holding the largest standardized
  statistic, in every program of the combined stratified test
  (`comb.method = 1`). On some programs those bounds led HiGHS 1.14.0.2
  to return, with the status “optimal”, a value of the combined
  statistic that is not the smallest value the hypothesis allows. In
  replication 1690 of a simulation in 20 strata of 50 units
  (combined_stephenson_tests, the cell where the gap between strata
  widens) that smallest value is 0.2546. With the bounds HiGHS returned
  0.9009. The p-value fell from 0.5420, the value Gurobi gives, to
  0.2830. A smallest value that comes out too large gives a p-value that
  is too small. Of the 6,120,000 p-values in the 18 cells of that
  design, 13 were more than 10 of the 2000 null draws below Gurobi’s.
- A HiGHS solve now counts as failed when it stops with an error or ends
  with a status other than optimal. HiGHS solves a stratified program
  first as CMRSS 0.2.20 did: without the bounds, with presolve on and
  then with presolve off. Only when both fail does it solve the combined
  program with the bounds, with presolve on and then off. The first two
  solves are 0.2.20’s, so a program that 0.2.20 solved to an optimum
  gets 0.2.20’s answer. The program for which the bounds were added in
  0.2.21 (replication 5541 of the cell where the top fifth on a
  covariate gains), which failed with presolve on and off without them,
  still solves. Tests in `tests/testthat/test-highs-solve-order.R` check
  the order of the solves and the program of replication 1690.
- When every solve fails, CMRSS stops with an error that lists each
  solve and why it failed. A simulation that sets
  `options(CMRSS.solver_failure = "na")`, added in 0.2.21, gets an `NA`
  p-value with a warning instead.

## CMRSS 0.2.21

### Fixed

- A null draw that equals the smallest value of the statistic under the
  hypothesis now counts as at or above it even when rounding puts it a
  few digits lower. The p-value is the share of null draws at or above
  that smallest value. CMRSS computes the smallest value by a sum over
  the observed ranks or by an integer program, and each null draw by a
  sum over a permuted assignment. So values that are equal in exact
  arithmetic could differ in their last digits. When the null draw came
  out lower it was not counted, and the p-value was too small. Two
  numbers now count as equal when they differ by less than 1e-9 times
  the larger of 1 and the size of the observed number.
- CMRSS applies this rule (new file `R/ties.R`) in
  [`pval_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_cre.md),
  in both p-value lines of
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md),
  in the combined p-value of
  [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md),
  and in the null draws’ shares in
  [`comb_null_dist_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_null_dist_cre.md).
  Those shares were computed as 1 - 997/1000, which is not the 3/1000
  that
  [`pval_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_cre.md)
  computes for the same count. Both interval functions decide whether to
  reject a value of c by the same rule, so each interval’s limits agree
  with its p-values.
- A p-value from
  [`pval_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_cre.md)
  or
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
  can only rise under this change, by at most the share of null draws
  tied with the observed value. The combined p-value of
  [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md)
  can move either way, because the null draws’ shares it is compared
  with change by the same rule. Tests in
  `tests/testthat/test-tied-null-draws.R` compare CMRSS with p-values
  and interval limits computed in whole numbers.
- The integer program that CMRSS gives HiGHS for a stratified test now
  has finite bounds on the variable holding each statistic and on the
  variable holding the largest standardized statistic. The Gurobi
  program is unchanged. Without the bounds, HiGHS 1.14.0.2 stopped with
  the C++ error “vector::reserve” on one program in a simulation in 20
  strata of 50 units, with presolve on and off. With them that program
  solves under either setting. The bounds exclude no value the program’s
  choices can produce, so no optimum changes. Each bound lies 0.001
  beyond the smallest or largest value its variable can take. With a
  margin of only a millionth of that value, HiGHS failed on a program
  whose coefficients were equal within each stratum. It returned the
  status “Solve error” and the objective 0, where the minimum was
  -3.266.
- When HiGHS finishes a stratified program without reaching an optimum,
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
  and
  [`com_block_conf_quant_larger()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_block_conf_quant_larger.md)
  now stop with an error. Through 0.2.20 CMRSS warned and used the
  objective HiGHS returned, though that objective is not the minimum the
  p-value needs. The error suggests two remedies.
  `opt.method = "LP_highs"` solves the linear program in which the
  choices need not be whole numbers. Its minimum is no larger, so its
  p-value is at least the one the integer program would give.
  `opt.method = "ILP_gurobi"` solves the integer program with Gurobi. A
  simulation that must keep going can set
  `options(CMRSS.solver_failure = "na")`.
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
  then returns an NA p-value and warns.

## CMRSS 0.2.20

### Fixed

- When HiGHS stops with an error on a stratified test’s integer program,
  CMRSS now solves the same program again with presolve off. Presolve is
  the pass in which HiGHS simplifies a program before solving it. On the
  Illinois Campus Cluster (Linux, x86-64, highs 1.14.0.2), presolve
  stopped with the C++ error “vector::reserve” in 16 of 180,000
  replications of a simulation in 20 strata of 50 units. Each time,
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
  stopped without a p-value. On the program that failed, HiGHS on the
  cluster with presolve off reaches the same optimum as HiGHS on a Mac
  with presolve on. The second solve runs only after an error, so no
  p-value CMRSS returned before changes. If both solves fail, the error
  reports both messages.

## CMRSS 0.2.19

### Changed

- Stephenson scores are now divided by the top unit’s score unless the
  method list sets `divide_by_top = FALSE`. The binomial coefficient
  choose(r - 1, s - 1) exceeds the largest double once it passes about
  1e308: with s = 500 that happens from n = 1,032 on, and every p-value
  came back NA. The divided scores are computed on the log scale and run
  from 0 to 1. Without strata every p-value is unchanged. With strata of
  unequal size the test changes, because each stratum’s scores are
  divided by a different number; before, the largest stratum carried
  nearly all the weight once s was large.

## CMRSS 0.2.18

### New

- [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  accepts `quantile = 1`, which tests the largest effect in `set`. With
  `-outcome` on the left of the formula and `c = 0`, that is a test of
  the null hypothesis that no unit was harmed. It used to require a
  quantile strictly below 1.

### Documentation

- The harm vignette has a new section, “A p-value for the hypothesis
  that no one was harmed”, with the test for the simulated example and
  for `electric_teachers`.

## CMRSS 0.2.17

### Documentation

- The harm vignette now plots the lower and upper bounds for every
  sorted effect. The sorted position k runs along the horizontal axis
  and the bound up the vertical axis, with a dashed line at 0. Infinite
  bounds are not drawn; a note gives how many there are. Circles mark
  where the lower bound first rises above 0 and where the upper bound is
  last below 0, and the text works out the count each one gives. Each
  plot’s title states the polynomial zeta values used, and the text
  links the section of
  [`?cmrss`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  that explains the default. The simulated example also plots the true
  sorted effects. The plotting function is written out in the vignette.

## CMRSS 0.2.16

### Documentation

- `README.md` installed the package from `jwbowers/CMRSS` and showed
  that repository’s check badge. GitHub now redirects `jwbowers/CMRSS`
  to the archived `bowers-illinois-edu/CMRSS_archive`, so the
  instructions installed an old version. The README now installs from
  `davidk91919/CMRSS`, shows that repository’s badge, and links the
  pkgdown site. `DESCRIPTION` points `URL` and `BugReports` at
  `davidk91919/CMRSS`, where the issues are filed.

## CMRSS 0.2.15

### Documentation

- New vignette, “Could anyone have been harmed?”
  ([`vignette("harm", package = "CMRSS")`](https://bowers-illinois-edu.github.io/CMRSS/articles/harm.md)).
  It shows how analyzing minus the outcome turns the package’s lower
  bounds into a lower count of harmed units, how the count of helped
  units gives an upper count of units that could have been harmed, and
  why the two analyses run at `alpha / 2` when reported together. It
  works through a simulated experiment in which 40 of 200 units are
  harmed while the average effect is positive, and through
  `electric_teachers`. `knitr` and `rmarkdown` join Suggests.

### Other changes

- The HiGHS solvers no longer print “LP matrix packed vector contains …
  values … ignored” on every solve. Stephenson scores with a large s
  give constraint-matrix entries at or below 1e-9, which HiGHS ignores
  and warns about. The package now removes them before calling HiGHS, so
  HiGHS solves the same problem as before. On `electric_teachers`,
  within sites, with s = 2, 11, 59, every bound from
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  is identical before and after.

## CMRSS 0.2.14

### New

- [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  reads an experiment from a formula and a data frame: `gain ~ TxAny`
  for a completely randomized experiment, `gain ~ TxAny | Site` for a
  block-randomized one. It returns lower confidence bounds for every
  sorted effect in the chosen set (`"treat"`, `"control"` or `"all"`)
  and, given `quantile`, a p-value for the hypothesis that the effect at
  that proportion of the set is at most `c`. It converts the proportion
  into the `k` each underlying function expects, which differs between
  [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md)
  (all units) and
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
  (treated units), and reports the `k` used. Writing `-gain` on the left
  bounds effects on minus the outcome, which is how to ask whether
  anyone could have been harmed.
  [`print()`](https://rdrr.io/r/base/print.html) reports how many units
  have bounds above `c`.
- The rank statistics are polynomial scores, (r/(n + 1))^(s - 1), with
  parameters `s` (the paper’s zeta); `scores = "stephenson"` uses
  Stephenson scores choose(r - 1, s - 1) instead. The default is three
  values, 2, s_max and round(sqrt(2 s_max)), where s_max = 4 m / q_min
  (at most n / 2) and q_min is the fewest treated units whose holding
  the top ranks would give a p-value at or below `alpha`. The section
  “Choosing s” of
  [`?cmrss`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  gives the reasoning and a simulation comparing grids. Polynomial
  scores are never 0, so they work in blocks of any size; with
  Stephenson scores, an s above a block’s size is lowered to that size
  so the block is not dropped.
- [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md),
  [`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md),
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md),
  [`com_block_conf_quant_larger()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_block_conf_quant_larger.md)
  and
  [`cmrss()`](https://bowers-illinois-edu.github.io/CMRSS/reference/cmrss.md)
  now warn, with class `"cmrss_ties_warning"`, when the outcome takes
  two values or when one value is shared by at least two units and more
  than 5 percent of them. Tied outcomes are ranked by row order, so
  reordering rows can change results (issue
  [\#5](https://github.com/davidk91919/CMRSS/issues/5)).
  `electric_teachers$gain` triggers the warning: 29 of 233 teachers
  share one value. No returned number changes.

## CMRSS 0.2.13

### Bug fixes

- The two stratified examples in `README.md`, the Quick Start and
  Example 1, stopped with an error. They passed `k = floor(0.9 * N)`,
  counted over all N units, to
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md),
  which since 0.2.7 counts `k` over the treated units only and so
  requires `1 <= k <= sum(Z)`. Both now use `k = floor(0.9 * sum(Z))`.
  The “Comparing Solvers” example used `k` and `c` without defining
  them; the Quick Start now defines both, and the comparison sets the
  same seed before each solver so the two null distributions match.
- [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)’s
  error for an out-of-range `k` now says that `k` counts treated units,
  gives the range `1..sum(Z)`, and points to
  `com_block_conf_quant_larger(set = "all")` for quantiles of all units.
  It used to cite a source line, `R/CMRSS_SRE.R:1034`, that a user of
  the installed package cannot see.
- [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
  now refuses a `k` that is not a whole number. It used to return a
  p-value for, say, `k = 2.5`.

`tests/testthat/test-readme-examples.R` runs every R chunk of the README
from a source checkout, so a stale example now fails `devtools::test()`.
No returned number changes.

## CMRSS 0.2.12

### Bug fixes

- [`com_block_conf_quant_larger()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_block_conf_quant_larger.md)
  now relabels a caller-supplied `Z.perm` for the control bounds. Those
  bounds come from the relabeled experiment, in which `Z` becomes
  `1 - Z` and `Y` becomes `-Y`, and each simulated assignment has to be
  relabeled the same way. The function passed `Z.perm` through unchanged
  for `set = "control"` and for the control half of `set = "all"`, so
  every simulated assignment scored the wrong units; on the
  `electric_teachers` data every control bound came back `-Inf`.
  [`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md)
  already relabeled `Z.perm`.
- The stratified interval function now counts the simulated assignments
  it actually has when it picks the critical value. It took position
  `floor(null.max * alpha) + 1` of the sorted null distribution using
  the argument `null.max`, even when the caller supplied a `Z.perm` or
  `stat.null` of a different length. With a 2000-column `Z.perm`, the
  default `null.max = 10^4` and `alpha = 0.10`, it took position 1001 of
  2000 and so tested at level 0.50. `null.max` is now set to
  `length(stat.null)`.
- `com_block_conf_quant_larger(set = "all")` now stops when given
  `stat.null`. The two halves of `set = "all"` need different null
  distributions whenever a stratum is not half treated, so one vector
  cannot serve both.

Results change only for callers who pass `Z.perm` or `stat.null`. When
neither is passed, `length(stat.null)` equals `null.max` and the bounds
are unchanged. None of the stratified scripts in the
combined_stephenson_tests paper passes either argument. Tests are in
`tests/testthat/test-sre-ci-user-null.R`.

## CMRSS 0.2.11

### New

- The Gurobi solvers now honour `options(CMRSS.gurobi.threads = n)`.
  Gurobi’s default is to use every core on the machine for a single
  solve, which is right for a caller solving one problem at a time and
  wrong for one that is already running in parallel. Running the
  combined_stephenson_tests SRE simulation as a `foreach` loop over 14
  workers, each solve took 14 threads, which put roughly 150 runnable
  threads on a 14-core machine: the load average reached 158 and the
  workers together drew 581 percent of CPU where 14 busy cores would be
  1400 percent. They were queueing rather than solving.

  Only the caller knows whether it is already parallel, so the thread
  count is the caller’s to set. Forked workers inherit R options, so one
  `options(CMRSS.gurobi.threads = 1)` before a parallel loop reaches
  every worker. The option is unset by default and nothing changes for
  anyone who does not set it.

  `Threads` is a resource setting rather than a modelling one, so
  capping it does not change the answer.
  `tests/testthat/test-gurobi-threads.R` checks that on a four-block
  problem, comparing the bounds from a capped solve against an uncapped
  one from the same seed.

## CMRSS 0.2.10

### New exported functions

- Six building blocks that were internal are now part of the public
  interface:
  [`sort_treat()`](https://bowers-illinois-edu.github.io/CMRSS/reference/sort_treat.md),
  [`rank_score()`](https://bowers-illinois-edu.github.io/CMRSS/reference/rank_score.md),
  [`min_stat()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat.md),
  [`null_dist()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist.md),
  [`null_dist_multiple()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist_multiple.md)
  and
  [`comb_null_dist_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_null_dist_cre.md).
  The package already exported the functions that answer a whole
  question, such as a p-value or a set of confidence bounds. Anyone
  assembling a procedure of their own needed the pieces those are built
  from, and the only route was `CMRSS:::`. The combined_stephenson_tests
  paper repository had been carrying a 1,731-line copy of this package’s
  code for exactly that reason. Each of the six now has a runnable
  example; none of their behaviour changed.

### Bug fixes

- [`comb_null_dist_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_null_dist_cre.md)
  took the number of draws from its `nperm` argument while filling its
  tail-probability matrix from a null distribution that was
  `ncol(Z.perm)` wide. When the two disagreed R recycled the values to
  fit, and the result was a null distribution of the wrong length built
  from repeated entries. The count now comes from the null distribution
  in hand, which is what
  [`null_dist_multiple()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist_multiple.md)
  and
  [`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md)
  already did.

  This was reachable from outside the package through
  [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md),
  which passes `nperm` straight down. On a 20-unit example with a fixed
  200-column `Z.perm`, `nperm = 200` gave `p = 0.8` and `nperm = 1000`
  gave `p = 0.000000`: the same data and the same permutations, and a
  rejection at any level, from an argument a caller could reasonably
  think was redundant once `Z.perm` was supplied. Callers who passed a
  matching `nperm`, including everything inside this package, are
  unaffected;
  [`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md)
  has set `nperm <- ncol(Z.perm)` on entry all along.

### Tests

- `tests/testthat/test-exports.R` pins the public interface and checks
  that the six newly exported functions compute what they did when
  internal.
- `tests/testthat/test-nperm-zperm-consistency.R` checks that a supplied
  permutation matrix decides the number of draws, for both
  [`comb_null_dist_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_null_dist_cre.md)
  and
  [`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md).

## CMRSS 0.2.9

### PLAN item 1B settled: the wider column range was redundant, not wrong

- [`comb_matrix_block_stratum()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_matrix_block_stratum.md)
  enumerated exempt counts `0:n_b` where the index counts treated units
  whose effect exceeds the threshold and so cannot exceed `m_b`.
  [`min_stat()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat.md)
  exempts `min(m, n - k)` units, so every column past `m_b` repeated the
  `m_b` column’s value while carrying a larger index into the stratum
  solver’s budget constraint. Such a column uses more of that budget for
  the same objective, so no optimal solution used one.

- **No number changes.** The range is now `0:m_b`. `comb.method = 2`
  p-values are identical. The tests rebuild the wider matrix and confirm
  the solver returns the same objective at every budget from 0 to
  `sum(m_b)`.

- [`comb_matrix_block_stratum()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_matrix_block_stratum.md)
  also uses
  [`min_stat_path()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat_path.md)
  now, and
  [`max_comb_matrix_block_stratum()`](https://bowers-illinois-edu.github.io/CMRSS/reference/max_comb_matrix_block_stratum.md)
  forwards the caller’s precomputed scores and block summary instead of
  passing `NULL` and making them be rebuilt at every threshold.

## CMRSS 0.2.8

### One ranking per block instead of m_b + 1

- [`comb_matrix_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_matrix_block.md)
  obtains the whole sequence of exempt counts from a single call to
  [`rank()`](https://rdrr.io/r/base/rank.html) through the new internal
  [`min_stat_path()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat_path.md),
  in place of `m_b + 1` separate
  [`min_stat()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat.md)
  calls that each re-ran
  [`sort_treat()`](https://bowers-illinois-edu.github.io/CMRSS/reference/sort_treat.md)
  and [`rank()`](https://rdrr.io/r/base/rank.html) over the same block.

- **No number changes.** The identity is exact, not an approximation:
  the exempted units are the treated units with the largest ranks, so
  every remaining rank is its original shifted up by the exempt count,
  and the exempted units occupy the lowest ranks and are all treated, so
  they contribute a fixed partial sum of the scores. Checked against
  [`min_stat()`](https://bowers-illinois-edu.github.io/CMRSS/reference/min_stat.md)
  on 1,200 random designs with ties and at exact breakpoints, agreeing
  to 1e-10, and
  [`comb_matrix_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_matrix_block.md)
  is pinned against stored values.

## CMRSS 0.2.7

### Documentation

- Clarified the treated-only convention of
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
  in the function’s docstring and example: `k` is in `1..sum(Z)` (number
  of treated units), and the function tests the treated-only hypothesis
  `H_{k,c}^treat`. The example now uses `k <- floor(0.9 * sum(Z))`.

### Tests

- Re-enabled 10 tests previously skipped pending the k-convention
  resolution (`tests/testthat/test-CMRSS_SRE.R`, `test-pval_scre.R`,
  `test-pval-cre.R`, `test-solvers.R`). Each `k` formula was updated
  from the all-units convention to the treated-only convention.
- The two cross-validation tests against
  [`RIQITE::pval_quantile`](https://li-xinran.github.io/RIQITE/reference/pval_quantile.html)
  (`test-pval-cre.R`, `test-pval_scre.R`) now pass a shared `Z.perm`
  permutation matrix to both packages and apply the translation
  `k_R = k_C + (n - m)` between RIQITE’s all-units `k` and CMRSS’s
  treated-only `k`. Under this setup the two packages’ p-values agree
  exactly.
- The four gurobi-gated solver-equivalence tests in `test-solvers.R` had
  the same latent k-convention bug; their `k` formulas are now
  treated-only.

## CMRSS 0.2.6

### Bug fixes

- [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
  now validates that `k` lies in `1..sum(Z)` and errors with a clear
  message otherwise. Previously, `k > sum(Z)` made the LP infeasible and
  the function silently returned `p.value = 0` with `test.stat = Inf` (a
  false rejection). The function tests the treated-only hypothesis
  `H_{k,c}^treat`, so `k` must not exceed the number of treated units.

## CMRSS 0.2.5

### Performance

- Avoid large `n x nperm` permutation matrices by default:
  - CRE null generation
    ([`null_dist()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist.md),
    [`null_dist_multiple()`](https://bowers-illinois-edu.github.io/CMRSS/reference/null_dist_multiple.md))
    now streams permutations in chunks when `Z.perm` is not supplied
    (new `chunk_size` argument).
  - SRE null generation
    ([`com_null_dist_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_null_dist_block.md),
    [`com_null_dist_block_stratum()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_null_dist_block_stratum.md))
    now generates permutations in chunks when `Z.perm` is not supplied
    (new `chunk_size` argument).
- Speed up stratified runs with many blocks:
  - [`summary_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/summary_block.md)
    now builds `units.block` via
    [`split()`](https://rdrr.io/r/base/split.html) (reduces `O(n·B)`
    scanning to `O(n)`).
  - Block-randomized chunk generation uses fast paths for common
    small-block cases (e.g., `mb == 1`, `mb == nb - 1`) and an internal
    cache for small `combn(nb, mb)` patterns.
- Speed up `comb.method = 2` null distribution:
  - [`com_null_dist_block_stratum()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_null_dist_block_stratum.md)
    now computes per-block statistics with matrix operations instead of
    per-permutation nested loops.
- Reduce allocation/copying overhead in solver setup:
  - Solver constraint triplets are now assembled via list accumulation
    rather than repeated [`c()`](https://rdrr.io/r/base/c.html) growth.
- Minor speed improvement in generalized CI code:
  - [`ci_lower_quantile_generalize()`](https://bowers-illinois-edu.github.io/CMRSS/reference/ci_lower_quantile_generalize.md)
    no longer grows results with repeated
    [`rbind()`](https://rdrr.io/r/base/cbind.html) inside a loop.

### Bug Fixes

- [`rank_score()`](https://bowers-illinois-edu.github.io/CMRSS/reference/rank_score.md)
  consistently returns a numeric vector (avoids 1-column matrix output
  when `scale = TRUE`).

### Testing

- Added unit tests for internal block-permutation chunk generation and
  for equivalence of the vectorized
  [`com_null_dist_block_stratum()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_null_dist_block_stratum.md)
  implementation to a naive reference computation.
