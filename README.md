# adonis3

A faster equivalent of `adonis2()` from the R package
[vegan](https://github.com/vegandevs/vegan): permutational multivariate analysis
of variance (PERMANOVA) on distance matrices. With the same permutations it
returns the same sums of squares, F statistics and p-values, except in the cases
listed under [Differences](#differences-from-adonis2).

## Installation and use

The CRAN version of vegan is enough: `adonis3` only uses its `vegdist()` function. The
development version 2.8-0 is needed only to rerun the benchmark script and for three
tests that compare results with newer `adonis2` features.

From the folder that contains the repository:

```r
install.packages("adonis3", repos = NULL, type = "source")
```

```r
library(adonis3)
data(dune, dune.env, package = "vegan")

adonis3(dune ~ Management + A1, data = dune.env)                   # overall
adonis3(dune ~ Management + A1, data = dune.env, by = "margin")    # each term given the others
adonis3(dune ~ A1 + Condition(Management), data = dune.env)        # partial model
adonis3(dune ~ Management, data = dune.env, permustat = "modified-F")
adonis3(dune ~ Management + A1, data = dune.env, test = "moments") # no permutations
```

## Similarities with `adonis2`

- The arguments of `adonis2` keep their names, order and defaults.
- The same seed gives the same permutations, and so the same p-values.
- The result has the same layout and class (`anova.cca`), so it prints the same
  way and works with `vegan::permustats()`.
- `by = NULL`, `"terms"`, `"margin"` and `"onedf"`, `strata`, `permute::how()`
  designs, permutation matrices, `sqrt.dist`, `add`, `na.action` and `parallel`
  are all supported.
- Without `Condition()`, whole observations are permuted, not residuals, also for
  `by = "margin"`. With `Condition()`, residuals given the conditions are permuted.
- Like `adonis2`, the default test is sensitive to differences in dispersion
  between groups. `permustat = "modified-F"` allows for them in one-way and fully
  crossed designs.

## Differences from `adonis2`

| | `adonis2` | `adonis3` |
|---|---|---|
| Permutations | One at a time, in C | In blocks, with matrix products |
| `Condition()` and `permustat = "modified-F"` | Development version 2.8-0 only | Available with CRAN vegan 2.7-8 too |
| `add = "lingoes"` or `"cailliez"` | Corrected in 2.8-0, according to its changelog | Agrees with 2.8-0 |
| P-values without permutations | No | `test = "moments"` |
| `permutations = 0` | p = 1 | p = `NA` |
| Terms overlapping `Condition()` | See below | See below |
| `offset()` in the formula | No specific check | Error |

### Terms that overlap the conditions

In a model such as `A * B + Condition(A)`, the main effect of `A` is redundant and
is dropped from the observed statistic. In vegan 2.8-0 it comes back in the permuted
statistics, which makes them too large. `adonis3` removes the conditions from the
model terms first, so both have the same degrees of freedom.

Rejection rates at the 5% level in 2,000 simulated data sets where only `A` had an
effect (4 x 3 design, 3 replicates, 199 permutations; standard error about 0.5
percentage points):

| | Expected | vegan 2.8-0 | `adonis3` |
|---|---|---|---|
| Overall test | 5% | 0.05% | 5.0% |
| Term `B` | 5% | 2.2% | 4.5% |

Writing the model without the redundant term, as in
`B + A:B + Condition(A)`, does not necessarily avoid the overlap, because `A:B` can
itself contain `A`. Models whose terms do not overlap the conditions agree with vegan.

## Why it is faster

Let `G` be the double-centred matrix of `-D^2 / 2` and `Q` an orthonormal basis of the
centred predictors. The model sum of squares of a permutation is the trace of
`Q' G[p, p] Q`. Reordering `G` by `p` is the same as reordering the rows of `Q` by the
inverse of `p`. `adonis3` therefore leaves `G` alone, places many reordered copies of
`Q` side by side, and multiplies them by `G` in one call.

Seconds for 999 permutations with 600 observations (Apple M3 Max, R's bundled BLAS):

| | `adonis2`, 1 core | `adonis2`, 4 cores | `adonis3`, 1 core | `adonis3`, 4 cores |
|---|---|---|---|---|
| Overall | 5.4 | 1.7 | 0.57 | 0.20 |
| `by = "terms"` | 8.9 | 2.5 | 0.56 | 0.20 |
| `by = "margin"` | 16.5 | 5.5 | 0.70 | 0.22 |
| With `Condition()` | 12.3 | 3.5 | 0.66 | 0.24 |

The [benchmark vignette](vignettes/benchmark.Rmd) covers 50 to 600 observations, where
`adonis3` was 4 to 23 times faster on one core.

With about 100 observations, extra cores do not help.

## P-values without permutations

`test = "moments"` computes the exact mean, variance and skewness of the permutation
distribution and fits a Pearson type III distribution to them. The moments are exact;
the p-value is an approximation. Compared with 49,999 permutations:

| Data | Test | Permutations | Moments |
|---|---|---|---|
| dune, n = 20 | Overall | 0.00048 | 0.00068 |
| dune, n = 20 | A1 | 0.0222 | 0.0215 |
| Simulated, n = 100 | Overall | 0.0085 | 0.0086 |
| Simulated, n = 100 | Continuous predictor | 0.0380 | 0.0395 |

Very small p-values are the least accurate. It needs free permutations and at least
six observations, and is not available with `strata`, `Condition()` or modified-F.

## Tests

The tests compare results with `vegan::adonis2()` and `vegan::dbrda()`, and with
`lm()`, Welch's t-test and complete enumeration of permutations. They pass with vegan
2.7-8 and 2.8-0; comparisons that need 2.8-0 are skipped on older versions.

```r
devtools::test()
```

## References

- Anderson, M.J. (2001) A new method for non-parametric multivariate analysis of
  variance. *Austral Ecology* 26, 32-46.
- Anderson, M.J. et al. (2017) Some solutions to the multivariate Behrens-Fisher problem
  for dissimilarity-based analyses. *Australian & New Zealand Journal of Statistics* 59,
  57-79.
- McArdle, B.H. and Anderson, M.J. (2001) Fitting multivariate models to community data.
  *Ecology* 82, 290-297.
