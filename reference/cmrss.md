# Inference about quantiles of individual treatment effects from a formula

`cmrss()` reads an experiment from a formula and a data frame and
returns lower confidence bounds for the sorted individual treatment
effects, and, when `quantile` is given, a p-value for the hypothesis
that one of those effects is at most `c`. It builds the rank statistics,
converts a proportion into the `k` each underlying function expects, and
calls
[`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md)
and
[`comb_p_val_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/comb_p_val_cre.md)
for a completely randomized experiment or
[`com_block_conf_quant_larger()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_block_conf_quant_larger.md)
and
[`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md)
for a block-randomized one.

## Usage

``` r
cmrss(
  formula,
  data,
  quantile = NULL,
  c = 0,
  set = "all",
  scores = c("polynomial", "stephenson"),
  s = NULL,
  tied_share = NULL,
  tied_share_highest = NULL,
  alpha = 0.05,
  nperm = 10^4,
  tol = 0.01,
  opt.method = "ILP_auto"
)
```

## Arguments

- formula:

  `outcome ~ treatment` for a completely randomized experiment, or
  `outcome ~ treatment | block` for a block-randomized one. The
  treatment must be coded 0/1 or `TRUE`/`FALSE`. Writing `-outcome` on
  the left multiplies every outcome by -1, which turns the lower bounds
  into upper bounds on the original effects: the way to ask whether
  anyone could have been harmed.

- data:

  A data frame holding the variables in `formula`.

- quantile:

  Optional proportion above 0 and at most 1. For `M` units in `set`,
  `cmrss()` tests whether the `k`-th smallest effect is at most `c`. It
  uses the first rank `k` with `k / M >= quantile` and reports it in
  `test$k`. For example, with 164 treated units, `quantile = 0.9` and
  `set = "treat"` give rank 148 because `147/164 < 0.9 < 148/164`. A
  proportion copied from `bounds$proportion` selects its own row. A
  positive proportion below `1 / M` selects the smallest effect.
  `quantile = 1` selects the largest. With `-outcome` on the left and
  `c = 0`, that tests the hypothesis that no unit in `set` was harmed.

- c:

  The threshold in the tested hypothesis, and the value against which
  [`print()`](https://rdrr.io/r/base/print.html) counts bounds.

- set:

  Which units' effects to bound: `"treat"`, `"control"`, or `"all"`.

- scores:

  `"polynomial"` (the default) or `"stephenson"`. A polynomial score
  with parameter s gives the unit at rank r, counting from the smallest
  outcome, the score (r/(n + 1))^(s - 1). The paper behind this package
  writes this parameter zeta. A Stephenson score with parameter s gives
  the unit the score choose(r - 1, s - 1). In a block-randomized
  experiment both are computed within each block, with that block's size
  as n. With the same s the two scores are close whenever r is much
  larger than s; see the section "Choosing s".

- s:

  Score parameters, one rank statistic per value; the test combines
  them. They are zeta for polynomial scores and s for Stephenson scores.
  The default depends on the design and is described in the section
  "Choosing s" below. With polynomial scores in a block-randomized
  experiment the default is a list with one set of values of zeta for
  each block. Values that the user gives are used in every block. With
  Stephenson scores, an s above a block's size is lowered to that size.
  Polynomial scores are never 0 and need no change.

- tied_share:

  With the default polynomial scores, the share b of the units at the
  lowest outcome that sets the lowest value of zeta for effects among
  treated units: one number from 0 to 1, or, in a block-randomized
  experiment, one number for each block, with the block labels as names,
  or without names in the order of the levels of the block when it is a
  factor and of its sorted labels otherwise. The default, `NULL`, starts
  every set at 1.01. `cmrss()` does not compute b from the outcomes. It
  warns, with a warning of class `"cmrss_tied_share_warning"`, when the
  observed share would raise the lowest value of zeta, and the warning
  gives the value to copy. See the section "Choosing s" for when the
  test keeps its level with a b taken from the observed outcomes.
  `tied_share` is not used when `s` is given, with
  `scores = "stephenson"`, or with `set = "control"`.

- tied_share_highest:

  The share of the units at the highest outcome, given in the same form
  as `tied_share`. It sets the lowest value of zeta for effects among
  control units, as `tied_share` does for effects among treated units,
  because for control units `cmrss()` ranks the outcomes multiplied by
  -1. `cmrss()` warns in the same way when the observed share at the
  highest outcome would raise that lowest value. `tied_share_highest` is
  not used when `s` is given, with `scores = "stephenson"`, or with
  `set = "treat"`. `cmrss()` warns, with a warning of class
  `"cmrss_unused_share_warning"`, when the user gives `tied_share` with
  `set = "control"` or `tied_share_highest` with `set = "treat"`.

- alpha:

  One minus the confidence level. With `scores = "stephenson"` it also
  enters the default `s`.

- nperm:

  Number of simulated random assignments used to approximate the
  randomization distribution. CMRSS uses fastRI's `"cpp_rule"` sampler
  for complete randomization and `"cpp_pairs"` for blocked experiments.
  Both require R's default `sample.kind = "Rejection"` for random draws.
  See
  [`assign_CRE()`](https://bowers-illinois-edu.github.io/CMRSS/reference/assign_CRE.md)
  and
  [`assign_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/assign_block.md).

- tol:

  Precision of the confidence bounds.

- opt.method:

  Solver for block-randomized experiments; see
  [`pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.md).

## Value

An object of class `"cmrss"`: a list with `bounds`, a data frame with
one row per sorted effect in `set` (columns `k`, `proportion`, `lower`),
`test` (when `quantile` is given: `k`, `c`, `p.value`), and the settings
used. Among them `s` holds the values of zeta or s used for effects
among treated units, a list with one set for each block when the default
polynomial scores are used in a block-randomized experiment. `s_control`
holds the values used for effects among control units. `s` is `NULL`
with `set = "control"` and `s_control` is `NULL` with `set = "treat"`,
because `cmrss()` then computes nothing for that group. `tied_share` and
`tied_share_highest` hold the shares for each block: the arguments, or 0
in every block when an argument is `NULL`.

## Choosing s

A polynomial rank statistic with parameter s gives the unit at rank r,
counting from the smallest outcome, the score (r/(n + 1))^(s - 1), and
sums the scores of the treated units. The paper behind this package
writes this parameter zeta. Write u = r/(n + 1). The top 1/s of the
ranks carry about the fraction 1 - (1 - 1/s)^s of the total score: 0.75
at s = 2, and no less than 1 - 1/e = 0.63 for any s. So s = 2, whose
score is proportional to the rank and gives the Wilcoxon statistic,
detects effects shared by most units, and a large s detects large
effects confined to a few units. A Stephenson score with the same s,
choose(r - 1, s - 1), divided by the top unit's score, is the product of
(r - j)/(n - j) over j = 1, ..., s - 1, which is close to (r/n)^(s - 1)
when r is much larger than s. So the two families put nearly the same
relative weight on each rank in large samples.

With polynomial scores the default values of zeta run from a lowest
value to a highest value. The highest is n / 2 in a completely
randomized experiment and the block's size in a block-randomized one.
The lowest is 1.01, unless the user gives in `tied_share` a share b of
the units at the lowest outcome. Then the lowest is (1 + 1 / log(1 / b))
/ 2 when that is above 1.01, which happens when b is above 0.375: it is
1.48 when b = 0.6 and 2.74 when b = 0.8. Between the two ends the values
are spaced so that 2 zeta - 1 grows by the same ratio from each value to
the next, and there are as few values as keep that ratio at or below
2.24. Under no effect, the statistics at two values of zeta have a
correlation over the random assignments that falls as their ratio of 2
zeta - 1 grows. With the ratio at or below 2.24, every value of zeta
between the lowest and the highest has correlation at least 0.98 with
the statistic at some value in the set, so a value added between them
would nearly repeat a statistic already present. Each value is then
rounded to two decimals, because `cmrss()` computes the scores without
rounding error only for a zeta with at most three decimals. With 30
units the default is 1.01, 1.5, 2.45, 4.3, 7.92, and 15. With 200 units
it is 1.01, 1.58, 2.8, 5.39, 10.88, 22.55, 47.34, and 100. With 200
units and `tied_share = 0.6` it is 1.48, 2.61, 5.07, 10.37, 21.82,
46.56, and 100.

`cmrss()` does not take b from the observed outcomes on its own, because
of what we can prove about the level of the test. Under the hypothesis
that the k-th smallest effect is at most c, some units can have effects.
The observed outcomes then depend on the random assignment, and so does
the share of units at the lowest observed outcome. A set of values of
zeta computed from that share would differ from one assignment to
another. The proof that the combined test rejects a true hypothesis with
probability at most `alpha` uses the same set at every assignment. We
have small experiments in which a set computed from the observed share
gave P(p \<= 37/252) = 38/252 and P(p \<= 90/924) = 95/924. So the
default starts at 1.01 whatever the outcomes are. When more than 38
percent of the units have the lowest outcome, a set that starts higher
has more power in our simulations: with 80 percent of the units at the
lowest outcome, the set that starts at 1.01 had about 5 percentage
points less power than the best set. `cmrss()` then warns and gives the
share, the lowest value of zeta for that share, and the value of
`tied_share` that selects it. A user who sets `tied_share` from the
observed outcomes has a test whose level we have proved only when
treatment moves no unit onto or off the lowest outcome: for example,
when the lowest outcome is a floor, such as 0 for earnings, that
treatment neither lifts a unit from nor drops a unit to. A user who
knows the share before seeing the outcomes, from the design or from
earlier data, can give it without that condition.

When the lowest value would reach or pass the highest, the set is the
highest value alone. With 10 units and `tied_share = 0.9`, (1 + 1 /
log(1 / 0.9)) / 2 = 5.25, which passes n / 2 = 5, so the set is 5 alone.
A completely randomized experiment of 2 units is one pair: with one unit
treated, every increasing score gives the same test, and the set is zeta
= 2.

In a block-randomized experiment each block has its own set, from its
own lowest value to its size, and the share b in `tied_share` is the
block's own. Every block gets the same number of values, the most that
any block needs, and statistic h adds the h-th value of each block's
set. A block whose set is its highest value alone repeats that value.
When every block has 2 units, a design of matched pairs, the treated
unit of each pair has rank 1 or 2 within its pair, so every value of
zeta gives the sign test, and `cmrss()` uses zeta = 2 alone. Pairs mixed
with larger blocks keep the full set.
[`print()`](https://rdrr.io/r/base/print.html) reports the number of
values and names each block whose set does not run from 1.01 to its
size.

`tied_share` sets the values of zeta for effects among treated units
only. For effects among control units `cmrss()` calls the control units
treated and ranks the outcomes multiplied by -1, so the units that are
tied at the lowest value of what it ranks are the units at the highest
outcome. The share b for control units is therefore the share of the
units at the highest outcome, and the user gives it in
`tied_share_highest`. Everything above about `tied_share` holds for
`tied_share_highest` with "highest" in place of "lowest": the formula
for the lowest value of zeta, the warning, and the condition under which
we have proved the level. With `set = "all"`, `cmrss()` uses the set
from `tied_share` for the treated units' limits and the set from
`tied_share_highest` for the control units' limits. In a simulation with
1,000 units, 80 percent of them at the lowest outcome, the test that no
control unit had a positive effect had power 0.576 with the set that
starts at 1.01 and 0.100 with the set that starts at 2.74.

With `scores = "stephenson"` the default uses three values: 2, s_max,
and their geometric middle, sqrt(2 x s_max) rounded to an integer. s_max
depends on the number of treated units, m, and the number of units, n,
through two steps.

First, q_min is the fewest treated units whose effects could be detected
at level `alpha`. Suppose only q treated units respond, their effects
give them the q largest outcomes, and no other unit has an effect. The
data most unlike the null hypothesis of no effect are then those in
which the q largest outcomes all belong to treated units. Under no
effect that happens with probability (m/n)((m - 1)/(n - 1)) ... ((m -
q + 1)/(n - q + 1)). q_min is the smallest q for which this probability
is at most `alpha`. With n = 200, m = 100 and alpha = 0.05, q = 4 gives
0.061 and q = 5 gives 0.030, so q_min = 5.

Second, s_max = 4 m / q_min, rounded down and never above n / 2. In a
simulation of a completely randomized experiment with n = 200 and m =
100, in which a fraction p of the units responded with a large effect
and the rest had none, the most powerful single Stephenson statistic had
s between about 2/p and 4/p. With q treated responders, p is about q /
m, so 4/p is 4 m / q. In the scenario with about 5 treated responders,
power peaked at s = 80 = 4 x 100 / 5. Above about s = n / 2 the scores
put nearly all their weight on the few top ranks, and power stopped
changing.

|                                       |       |       |           |
|---------------------------------------|-------|-------|-----------|
| Design                                | q_min | s_max | Default s |
| n = 200, m = 100                      | 5     | 80    | 2, 13, 80 |
| `electric_teachers`: n = 233, m = 164 | 9     | 72    | 2, 12, 72 |
| n = 30, m = 15                        | 4     | 15    | 2, 5, 15  |
| n = 100, m = 20                       | 2     | 40    | 2, 9, 40  |

In a block-randomized experiment q_min and s_max are computed from the
total n and the total m, and the same values of s are used in every
block. A Stephenson score with s above the block's size would be 0 for
every unit in the block, so such an s is lowered to the block's size
n_b. The score choose(r - 1, n_b - 1) is then 1 for the top rank and 0
below it, so the block counts toward the statistic exactly when its
highest outcome belongs to a treated unit. A polynomial score is never
0, so a value of zeta that the user gives keeps every unit of a small
block in the statistic. With a large zeta almost all of the block's
weight sits on its top unit: in a block of 5 with zeta = 80, the top
unit scores (5/6)^79 = 6 x 10^-7 and the next unit (4/6)^79 = 1 x
10^-14.

The default combines several values because of how the combined test
works. The combined test rejects when the smallest of the separate
p-values is at or below a cutoff, the 5th percentile (for
`alpha = 0.05`) of that smallest p-value over random assignments under
no effect. With one statistic the cutoff is `alpha`. Each added
statistic can only lower the cutoff, and that is the only way it can
lower power: the test keeps the smallest p-value, so a statistic that
carries no information never makes the smallest p-value larger. The
cutoff falls most when the added statistic differs from those already
present. Statistics with nearby s values reach small p-values on the
same assignments; under no effect, the polynomial statistics with s = 6
and s = 10 have correlation 0.96. So the range of s, not the number of
values, sets the cutoff.

The table gives simulated power at level 0.05 for polynomial scores with
n = 200 and m = 100, standard normal control outcomes, and a fraction of
units responding with the stated effect, from 2000 replications (Monte
Carlo standard error at most 0.011). The last row gives each set's
cutoff.

|                          |       |       |           |                         |
|--------------------------|-------|-------|-----------|-------------------------|
| Units responding, effect | s = 2 | 2, 80 | 2, 13, 80 | 2, 4, 8, 16, 32, 64, 80 |
| 200, 0.35                | 0.79  | 0.73  | 0.72      | 0.72                    |
| 100, 0.8                 | 0.87  | 0.84  | 0.85      | 0.86                    |
| 40, 1.6                  | 0.60  | 0.71  | 0.79      | 0.80                    |
| 20, 2.5                  | 0.32  | 0.73  | 0.77      | 0.78                    |
| 10, 4                    | 0.15  | 0.64  | 0.60      | 0.59                    |
| 5, 6                     | 0.10  | 0.24  | 0.22      | 0.21                    |
| cutoff                   | 0.050 | 0.027 | 0.022     | 0.019                   |

Three values came within 0.02 of the seven-value grid in every scenario.
Two values lost 0.79 - 0.71 = 0.08 when 40 units responded, because no
value near the best s for that scenario, about 10, was present. Relative
to s = 2 alone, the three values 2, 13, and 80 gave up 0.79 - 0.72 =
0.07 when every unit responded and gained 0.60 - 0.15 = 0.45 when 10
responded. Stephenson scores with the same s values, on the same
simulated data, had power within 0.01 of these in every cell. These
simulations compared the sets in the table, which came before the
default for polynomial scores described above.

These numbers come from one outcome distribution, effects that are
either large or zero, and the null of no effect rather than the quantile
hypotheses; they show a pattern, not a guarantee. Supply your own `s`
when you have reason to expect effects confined to a smaller or larger
share of units than the default covers.

## See also

[`com_conf_quant_larger_cre()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_conf_quant_larger_cre.md),
[`com_block_conf_quant_larger()`](https://bowers-illinois-edu.github.io/CMRSS/reference/com_block_conf_quant_larger.md)

## Examples

``` r
data(electric_teachers)
# Completely randomized analysis, ignoring sites; few permutations so the
# example runs quickly. The outcome has many ties, so a warning is given.
fit <- cmrss(gain ~ TxAny, data = electric_teachers, set = "treat",
             nperm = 500, tol = 0.1)
#> Warning: 29 of 233 units (12 percent) share the outcome value 10. Tied outcomes are ranked by their order in the data, so reordering the rows can change p-values and confidence bounds (see https://github.com/davidk91919/CMRSS/issues/5). 
fit
#> cmrss: completely randomized experiment, 233 units, 164 treated
#> Polynomial scores with 8 values of zeta from 1.01 to 116.5: 1.01, 1.61, 2.9, 5.72, 11.83, 25.11, 53.93, 116.5
#> 500 simulated assignments
#> With 95 percent confidence, at least 79 of 164 treated units have effects on gain above 0.
head(fit$bounds)
#>   k  proportion lower
#> 1 1 0.006097561  -Inf
#> 2 2 0.012195122  -Inf
#> 3 3 0.018292683  -Inf
#> 4 4 0.024390244  -Inf
#> 5 5 0.030487805  -Inf
#> 6 6 0.036585366  -Inf

# Could anyone have been harmed? Effects on -gain are minus the effects
# on gain, so a lower bound above 0 here means some teachers lost.
harm <- cmrss(-gain ~ TxAny, data = electric_teachers, set = "all",
              nperm = 500, tol = 0.1)
#> Warning: 29 of 233 units (12 percent) share the outcome value -10. Tied outcomes are ranked by their order in the data, so reordering the rows can change p-values and confidence bounds (see https://github.com/davidk91919/CMRSS/issues/5). 
sum(harm$bounds$lower > 0)
#> [1] 0

# \donttest{
# Block-randomized by site (needs the highs package)
if (requireNamespace("highs", quietly = TRUE)) {
  cmrss(gain ~ TxAny | Site, data = electric_teachers, set = "treat",
        nperm = 500, opt.method = "ILP_highs")
}
#> Warning: 29 of 233 units (12 percent) share the outcome value 10. Tied outcomes are ranked by their order in the data, so reordering the rows can change p-values and confidence bounds (see https://github.com/davidk91919/CMRSS/issues/5). 
#> cmrss: block-randomized experiment, 233 units, 164 treated
#> Polynomial scores with 7 values of zeta in each block, from 1.01 to the size of the block
#> 500 simulated assignments
#> With 95 percent confidence, at least 43 of 164 treated units have effects on gain above 0.
# }
```
