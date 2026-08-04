# WZR2017

An R implementation of the identification and estimation methods for the
**survivor average causal effect (SACE)** developed in Wang, Zhou and
Richardson (2017), *Biometrika* **104**(3), 597–612.

When an outcome is truncated by death, comparing survivors across exposure
arms is not a causal contrast: the survivors in each arm are drawn from
different principal strata. The SACE restricts attention to the
*always-survivor* stratum — subjects who would survive under either exposure —
for which both potential outcomes are well defined:

```
SACE = E[ Y(1) - Y(0) | S(0) = 1, S(1) = 1 ]
```

## Installation

```r
# install.packages("remotes")
remotes::install_github("xjm2003/WZR2017")
```

## Quick start

```r
library(WZR2017)
set.seed(111)

sim <- makedata(2000, delta1 = 1, delta2 = 1)

fit <- PROP_ER(sim)
printSACE(fit)

boot <- bootstrap(fit, samples = 500)
boot$SD
boot$CI
```

## Estimators

The SACE is not identified without further assumptions. This package
implements three identification routes from the paper, plus a baseline.

| Function | Identifying assumptions | Notes |
| --- | --- | --- |
| `PROP_ER()` | Monotonicity, S-/Y-ignorability, exclusion restriction, substitution relevance (Assumptions 1–5) | Requires a substitution variable `A` |
| `PROP_SM()` | Assumptions 2–6, replacing monotonicity with stochastic monotonicity | Takes a sensitivity parameter `rho` |
| `PROP_NI()` | Assumptions 1–3, 5 and 7, replacing the exclusion restriction with no interaction | Robust to exclusion-restriction violations |
| `Naive()` | — | OLS among observed survivors; biased by design, included for comparison |

`PROP_ER()`, `PROP_SM()` and `PROP_NI()` fit the survival models by joint
maximum likelihood with analytic gradients via `stats::optim()`, then recover
the outcome-model coefficients by least squares. Asymptotic variances are
obtained by the delta method using `numDeriv`; `bootstrap()` provides a
nonparametric alternative.

All estimators take a single `data` argument: a list with components `Z`
(exposure), `S` (survival), `Y` (outcome, `NA` where `S == 0`), `X`
(baseline covariates) and `A` (substitution variable).

## Relationship to `tbd`

The paper's own authors maintain [`tbd`](https://CRAN.R-project.org/package=tbd)
on CRAN. This package was written independently as a course project and takes a
different interface: `tbd::sace()` exposes one entry point with an assumption
switch, whereas this package exposes one function per identification strategy
and adds `makedata()` for reproducing the paper's simulation design.
`inst/examples/compare_with_tbd.R` cross-checks the two.

## Known issues

**`makedata()` covariate coding.** The paper specifies the discrete covariate
`X1` as taking values `1` or `-1` with probability 1/2 each. The original 2024
version of this package drew `X1` from `{0, 1}`, shifting `E[X1]` from 0 to 0.5.
Since `u = (0.5, 0.5, 0.5)`, this moved `E[X'u]` by 0.25 and propagated into
`Pr(A = 1 | X)`, `Pr(Z = 1 | X, A)`, both survival probabilities and all outcome
means. The coding now follows the paper; the original line is preserved as a
comment in `R/makedata.R`.

The effect is material but does not by itself resolve the discrepancy between
this implementation's simulation output and the published tables. Over 150
replications at `n = 1000`, `delta1 = delta2 = 1` (bias ×100, true SACE = 1):

| `X1` coding | `PROP_ER` | `Naive` |
| --- | --- | --- |
| `{0, 1}` (original) | −0.4 (2.6) | +95.1 (0.6) |
| `{-1, 1}` (paper) | +6.2 (1.5) | +58.7 (0.6) |

Reconciling the remaining gap against the published tables is open.

## Reference

Wang, L., Zhou, X.-H. and Richardson, T. S. (2017). Identification and
estimation of causal effects with outcomes truncated by death. *Biometrika*
**104**(3), 597–612. [doi:10.1093/biomet/asx034](https://doi.org/10.1093/biomet/asx034)

## License

MIT © Jimin Xu
