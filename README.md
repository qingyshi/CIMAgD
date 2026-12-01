# CIMAgD

CIMAgD estimates an additive conditional average treatment effect (CATE) from aggregate randomized-trial reports, then averages it in a target population. Version 0.1.3 implements the paper’s method: normalized exponential tilting, linear-basis GMM, target subgroups and optional time models, identification/span diagnostics, and joint influence-function variance estimation. Two estimation methods are available: one CATE common to all trials (`method = "common"`, the default) or trial-specific CATEs whose transported effects are combined by minimum-variance linear pooling (`method = "MVLP"`).

For more than two treatments, the sister package [CINMA](https://github.com/qingyshi/CINMA) (causally interpretable network meta-analysis) extends CIMAgD to treatment networks; see [Network extension: CINMA](#network-extension-cinma).

## Quick example

```r
library(CIMAgD)
data(dataHF)
data(sumstatsPULSE)

# PULSE reports these three covariates, but not NYHA or BMI.
reports <- subset(dataHF, !subgroup %in% c("NYHA", "BMI"))
mu <- list(
  "EMPEROR-Preserved" = c(54.3, 54.3^2 + 8.8^2, .229, .491),
  "DELIVER" = c(54.3, 54.3^2 + 8.9^2, .261, .448),
  "DAPA-HF" = c(31.1, 31.1^2 + 6.8^2, .274, .451),
  "EMPEROR-Reduced" = c(27.2, 27.2^2 + 6.1^2, .309, .498)
)
fit <- CIMA(
  reports, mu,
  summaryX = sumstatsPULSE,
  formula_cate = ~ LVEF + preHHF + diabetes,
  formula_tilting = ~ LVEF + I(LVEF^2) + preHHF + diabetes,
  target_subgroups = list(
    diabetes = function(d) d$diabetes == 1,
    joint = function(d) d$LVEF < 40 & d$diabetes == 1
  ),
  seed = 20261016
)
fit
coef(fit)
vcov(fit)
fit$target$estimates
vcov(fit, type = "target")
```

This example uses a fitted copula as Q and reuses its draws for the target. `sumstatsPULSE$n = 50000` is the original example's illustrative sample size, not the clinical cohort size. `dataHF$Time = 1` is a default coding convention; it does not establish clinical comparability of the original outcome horizons. All 42 original rows are retained in `dataHF`. The `mu` vectors give each trial's LVEF mean, LVEF raw second moment, and the proportions with a history of heart-failure hospitalization and with diabetes; the two proportions equal the subgroup proportions implied by `dataHF` to three decimals.

## Common CATE or pooled trial-specific CATEs

`method = "common"` (default) assumes one CATE function transportable across all trials and the target population (A1) and estimates it from the stacked moments of all trials. The trials then jointly identify the CATE: a trial without subgroup reports for a covariate still contributes through its other moments.

`method = "MVLP"` implements Appendix A.7. It estimates a separate CATE for each trial from that trial's reports only, marginalizes every trial-specific CATE over the same target sample, and combines the trial-specific transported effects by minimum-variance linear pooling. It replaces A1-A2 by A1p (every trial-specific CATE, marginalized over the target, gives the same ATE) and A2p (every trial covers the target support), and needs identification within every trial. The input format is the same for both methods.

```r
# DAPA-HF and EMPEROR-Reduced report no LVEF subgroups, so a trial-specific
# CATE in LVEF is not identified for them:
# CIMA(..., formula_cate = ~ LVEF + preHHF + diabetes, method = "MVLP")
# stops with "J_m_theta for trial DAPA-HF is singular: rank 3 of 4".
pooled <- CIMA(
  reports, mu,
  summaryX = sumstatsPULSE,
  formula_cate = ~ preHHF + diabetes,
  formula_tilting = ~ LVEF + I(LVEF^2) + preHHF + diabetes,
  method = "MVLP",
  target_subgroups = list(diabetes = function(d) d$diabetes == 1),
  seed = 20261016
)
pooled
pooled$target$trial_estimates      # trial-specific transported effects, with pooling weights
pooled$target$estimates            # pooled effects
pooled$pooling$weights             # one weight vector per target estimand
pooled$diagnostics$identification  # moment-Jacobian rank of every trial
coef(pooled)                       # one column of CATE coefficients per trial
vcov(pooled, type = "trial")       # joint covariance of the trial-specific effects
```

The trial-specific transported effects share the target sample (and the Q sample when it differs), so they are correlated. Their joint covariance V follows A.7, including these shared-sample terms, and the pooled effect uses `w = V^{-1} 1 / (1' V^{-1} 1)`, with variance `1 / (1' V^{-1} 1)`. Every target estimand, i.e., the overall effect and each target subgroup at each horizon, is pooled with its own weights, and the joint covariance of the pooled estimates is returned. Weights can be negative when trial-specific effects are strongly correlated. Pooled subgroup effects additionally require the subgroup version of A1p. A singular V stops the fit unless a singularity method is chosen, in which case Moore-Penrose weights are used and Wald inference is withheld. Since the weights require V, MVLP computes the covariance even with `variance = FALSE` but then does not report it. In the HF example, the HFrEF and HFpEF trials enroll different LVEF ranges, so A2p is doubtful; the example only illustrates the interface.

For MVLP, `coef()` returns a term-by-trial matrix, `predict()` returns one CATE column per trial, `fit$CATE$theta` and `vcov(fit)` use stacked `trial:term` coefficients, and `fit$ATE$by_trial` lists the trial-specific overall effects. A supplied `W` contributes only its trial-diagonal blocks, the Hansen two-step inverts each trial's own moment covariance block, and the reconstruction weight is block diagonal by trial for both methods.

## Network extension: CINMA

[CINMA](https://github.com/qingyshi/CINMA) is the sister package for causally interpretable network meta-analysis. It extends CIMAgD from one treatment comparison to a network of two-arm trials comparing several treatments. CINMA models one node function per treatment, whose differences are coherent CATEs for every comparison, and estimates all comparisons in a target population, overall and in target subgroups. It accepts individual participant data, aggregate reports in the CIMAgD format (`data_agd` with `mu`, and `Q` or `summaryX`), or both. Its aggregate-data estimator carries over CIMAgD's exponential tilting, one-step GMM and A.6.3 covariance reconstruction.

The two packages name their GMM procedures explicitly. In CINMA, "two-step GMM" is the estimator for mixed individual and aggregate data. In CIMAgD, `"Hansen two-step"` refits with the inverse estimated moment covariance.

## Aggregate reports

Each row is an overall or subgroup additive contrast for one trial, comparison and horizon. Arm 1 is treatment; arm 2 is control.

| Columns | Meaning / default |
|---|---|
| `trial`, `subgroup`, `stratum` | Required identifiers. `subgroup="overall"`, `stratum="TRUE"` denotes an overall report. |
| `event1`, `n1`, `event2`, `n2` | Required binary arm reports; event counts are integers. |
| `mean1`, `se1`, `n1`, `mean2`, `se2`, `n2` | Alternative continuous reports; SEs are standard errors of arm means, **not** outcome SDs. |
| `comparison` | Defaults to `"A vs B"`. Analyze one consistently oriented comparison per fit. |
| `TE`, `seTE` | Preserved when supplied; missing entries are calculated as arm 1 minus arm 2 and the independent-arm SE. Binary TE is a risk difference. |
| `n` | Defaults to `n1+n2`; a supplied value must agree. |
| `Time` | Defaults to 1. Used in the model only when `time_indexed=TRUE`. |

`prepare_agd()` validates and completes reports. Binary data need no mean/SE columns. Zero event counts require no continuity correction; zero reported variances remain zero. For the working control regression only, a zero arm SE uses the smallest positive arm SE as a finite weighting reference, or equal weights if all are zero; this is recorded in the fit.

A stratum can be a level label or a comparison such as `"x >= 40 & x <= 49"`, where `x` denotes the named subgroup variable. Boolean comparisons and `%in% c(...)` are supported; arbitrary executable expressions are not. Empty subgroups under Q fail explicitly.

Total trial size and allocation are inferred from an overall row or a disjoint exhaustive partition verified on Q. Otherwise supply `trial_info = data.frame(trial=..., n=..., allocation=...)`, where allocation is the treatment probability. Never infer a trial's total size from its largest subgroup alone.

## Tilting, input summaries and Q

`mu` is a trial-named list of point estimates corresponding to `formula_tilting`. Named vectors are matched to model-matrix column names. The normalization intercept is fixed at one and can be omitted from `mu`. A trial-named list of formulas supports different reported summaries across trials. Means, squared terms, interactions and subgroup indicators can all be basis functions.

Reported sample proportions do not replace the fitted normalizers `mean_Q(w_s * I_sj)`. Set `match_subgroup_proportions=TRUE` to add independent subgroup-proportion constraints explicitly. Redundant inconsistent constraints raise an error. In particular, the HF covariate summaries are rounded to three decimals, so they agree with the event-analysis denominators only up to rounding and the exact consistency check rejects them; the example keeps `match_subgroup_proportions=FALSE` and does not silently replace either source.

For empirical Q, pass a complete covariate data frame. `target=NULL` reuses Q and combines their influences. A separate target is treated as independent unless it is exactly identical to Q. `q_target_shared` can declare exact row-aligned reuse or independent sampling. Partial overlap is not automatically handled.

For a copula, supply one source using the constructor or an equivalent list:

```r
summaryX <- copula_summary(
  n = 2000,
  marginals = list(
    age = list(distribution = "normal", mean = 60, sd = 10),
    marker = list(distribution = "gamma", mean = 2, sd = 1),
    score = list(distribution = "beta", mean = .4, sd = .1),
    diabetes = list(distribution = "bernoulli", prob = .25)
  )
)
Q <- XCopula(summaryX, seed = 1)
```

Omitting `correlation` specifies independence. Otherwise supply a latent Gaussian correlation matrix, optionally named by covariate. Observed Pearson correlations for mixed or nonnormal margins generally differ from latent correlations. Existing `marginals` data frames with a `variable` column remain supported.

| Distribution | Permissible point summaries |
|---|---|
| `normal` | `mean`, `sd` |
| `bernoulli` | `prob` or `mean`, strictly between 0 and 1 |
| `gamma` | `mean`, `sd`; or `shape` and `rate`/`scale` |
| `beta` on (0,1) | `mean`, `sd`; or `shape1`, `shape2` |
| `lognormal` | Arithmetic `mean`, `sd`; or `meanlog`, `sdlog` |
| `exponential` | `mean` or `rate` |

Here `sd` describes the marginal distribution; it is not a sampling SE. Only point estimates are needed, with no sampling variance/covariance matrix.

* `q_method="plugin"` (default) holds these parameters fixed and draws exactly `summaryX$n` iid observations. Analytic Q variance treats these as an empirical sample. It excludes uncertainty in the supplied model parameters.
* `q_method="bootstrap"` treats the parameters as estimates. It simulates n observations, re-estimates marginal parameters and latent dependence, and refits tilting, CATE and target effects, assuming the Gaussian copula model is correct. Its covariance replaces the analytic Q component; trial and independent-target components remain analytic. `bootstrap_reps=200` by default. Failed replicates are recorded; more than 20% failures stop the fit.

Bootstrap marginal refits use sample moments for normal, Gamma and Beta; a sample proportion for Bernoulli; arithmetic moments for arithmetic lognormal inputs or log moments for log-scale inputs; and inverse sample mean for exponential rate. The uncertainty corresponds to these documented refitting rules. Marginal CDFs transform continuous covariates into Gaussian scores before dependence refitting. Mixed continuous/Bernoulli pairs use conditional probit likelihood, and Bernoulli pairs use bivariate threshold likelihood. A positive-definite projection of a refitted pairwise correlation matrix, when needed, is recorded in the returned summary.

Integration uses common Gaussian draws across bootstrap refits, with `bootstrap_mc_size=max(10000, 2*n)` by default. Increase it and check stability when support is sparse or tilts are concentrated.

## GMM estimation

Four GMM weightings are available. `fit$gmm$weighting` records the one used, and `print(fit)` reports it.

| Weighting | How to request it | Weight |
|---|---|---|
| One-step (default) | `gmm_method = "one-step"` | Diagonal `1/(n_s*seTE^2)` from the reported marginal variances; identity if any contrast SE is zero (decided within each trial with MVLP). |
| User-supplied | `W = ...` with `gmm_method = "one-step"` | The supplied positive-definite `W`, still a one-step fit. |
| Reconstruction | `gmm_method = "reconstruction"` | Inverse of each trial's full covariance of its reported effects, block diagonal by trial. |
| Hansen two-step | `gmm_method = "Hansen two-step"` | Inverse of the estimated full moment sampling covariance. |

`gmm_method = "reconstruction"` first fits the one-step pilot, then reconstructs each trial's joint covariance as in A.6.3 (or takes it from a supplied `Sigma`) and refits with the inverse of its effect block. This covariance is on the same `n_s` scale as the one-step weight, i.e., trial size times the sampling covariance, and its diagonal equals the one-step variances `n_s*seTE^2`. The reconstruction weight therefore keeps the one-step weight's scaling and adds the within-trial correlations between overlapping overall and subgroup reports. It contains no Q or covariate-summary uncertainty.

`gmm_method = "Hansen two-step"` is Hansen's two-step GMM, called `"two-step"` before version 0.1.2. It also starts from the one-step pilot, estimates the full moment sampling covariance, and refits with its inverse. This covariance includes the combined Q contribution and the joint trial effect/summary contributions; with MVLP, each trial inverts its own block.

Both second-stage weightings use a supplied `W` only as the pilot weight, hold their weight fixed in the final variance, and compute the covariance even with `variance=FALSE`. Purely redundant covariance directions are removed by a range inverse. Informative zero-variance directions, such as zero reported SEs, require one-step estimation or explicit `singularity_method="ridge"`. `fit$gmm` holds the pilot estimate and weight, and `fit$gmm$reconstruction` or `fit$gmm$optimal` the second-stage weight with its covariance, rank, inversion method and condition numbers.

An overall report together with exhaustive subgroup partitions makes the reports nearly linearly dependent. The inverted covariance is then nearly singular, and its inverse puts extreme weight on the nearly redundant directions. When the linear CATE does not fit all reports, the second-stage estimate can then move far from the one-step fit. `weight_condition` in `fit$gmm$reconstruction` or `fit$gmm$optimal` gives the scaled condition number of every inverted covariance on its range; exactly redundant directions get zero weight and do not count. When it exceeds `control$weight_condition_limit` (default 1e5), the fit is returned with a caution, issued as a warning and stored in `fit$cautions`; `Inf` disables the caution.

In the HF example the condition numbers are about 1e3, and there is no caution. In simulated data with five trials, each reporting an overall effect and three binary partitions, and a misspecified linear CATE:

* every second-stage estimate that moved more than three one-step SEs exceeded the default limit;
* no estimate below the limit moved more than 2.5 SEs.

When cautioned, compare with the one-step fit or remove redundant reports. The one-step weight remains the default.

With copula bootstrap and the Hansen two-step, refitted copulas estimate the pilot Q moment covariance. Either second-stage weight is held fixed across bootstrap coefficient fits, which is first-order equivalent under valid population GMM moments and avoids a nested bootstrap. The final analytic covariance is recomputed at the second-stage coefficients before its Q component is replaced by bootstrap covariance.

## Binary CATEs outside [-1, 1]

A linear CATE has no global bound. For binary outcomes it can leave [-1, 1] at some covariate values, typically at the extremes of a continuous covariate, even when every reported effect is a valid risk difference. Such individual CATE values are linear extrapolations, not risk differences. The target estimands, however, are averages of the CATE over the target population, and these can still be valid risk differences. CIMA therefore returns the fit with a caution instead of stopping:

* The caution is issued as a warning, stored in `fit$cautions` and shown by `print(fit)`.
* `fit$diagnostics$cate_range` gives the range of every fitted CATE (one per trial for MVLP) on Q and on a separate target sample, with the share of points outside [-1, 1].
* A transported effect outside [-1, 1] gets a separate caution, because it is not a risk difference.
* `predict()` warns when a predicted binary CATE leaves [-1, 1].

At such points the covariance reconstruction uses the CATE truncated to [-1, 1]; see the next section. The HF example's CATEs stay well inside [-1, 1].

## Variance and diagnostics

`fit$variance` exposes all Jacobians, the combined Q influence `xi_q`, trial influence covariances, and separate Q/trial components. A.6.3 reconstruction uses the tilted trial law, a working control regression and the CATE, then anchors reported contrast and available covariate-summary variances. Treatment-effect/summary cross-covariances are retained.

For binary outcomes, the working risks are `gamma0` from the control fit and `gamma1 = gamma0 + g`, where `g` is the CATE used by that trial (the common CATE, or the trial's own CATE with MVLP). Wherever `g` lies in [-1, 1], the control fit obeys the paper's bounds `max(0,-g) <= gamma0 <= min(1,1-g)`, which keep both risks in [0, 1]. Where a linear CATE leaves [-1, 1], no risks have difference `g`, and the working law uses the CATE truncated to [-1, 1] with the closest compatible pair: `(gamma0, gamma1) = (0, 1)` where `g > 1` and `(1, 0)` where `g < -1`. If the CATE stays in [-1, 1] on Q, as in the HF example, this is exactly the paper's constrained fit. If no working mean in the chosen basis satisfies the bounds, the unconstrained inverse-variance fit is projected onto the admissible risks at each point of Q, and the fit is flagged with infeasible risk bounds. All working risks therefore lie in [0, 1], and the reconstructed covariance is positive semidefinite. The default basis is the CATE basis; `formula_control` can select a smaller basis. Unidentified nuisance terms are dropped in formula order while retaining an intercept, and the selection is reported. This regression serves variance estimation only; it does not implement the A.8 arm-mean estimator or transport control risks to the target. Continuous reconstruction assumes constant residual variance within each arm, estimated from reported mean SEs and sample sizes; inspect the returned residual diagnostics.

The working control mean is chosen automatically, trial by trial. Each trial first fits its own trial-specific working mean, which needs no assumption about control risks in other trials. That fit is kept unless it fails or is unstable. The issues, from most to least severe, are:

1. estimation failure;
2. unidentified working terms;
3. an ill-conditioned weighted design (scaled condition number above `control$condition_limit`);
4. infeasible risk bounds;
5. active risk bounds;
6. for continuous outcomes, a zero residual variance.

Only for such a trial, CIMA fits a common working mean to the reported control means of all trials, each aggregated under its own tilted law and weighted by inverse squared SEs, while keeping that trial's basis, risk bounds and residual-variance reports.

The common fit replaces the trial-specific one only when it is strictly more stable, comparing the issues in this order. A tie keeps the trial-specific fit, because the common mean needs the stronger assumption that control risks transport across trials. Truncation of the CATE is not an issue of either fit, since both use the same CATE. When the CATE approaches or leaves [-1, 1], its truncation constrains the risk bounds of both fits alike, and the tie rule then keeps each trial's own fit.

This applies to both methods: with MVLP the CATEs stay strictly trial-specific, but the working mean may borrow information from other trials, because it only approximates the missing covariances and does not affect the consistency of either CATE estimator. The variance remains a working approximation in either case. `fit$variance$working_control` records, for every trial, the model, the detected issues, the reason, and the share of its tilted law at which the working CATE was truncated (`cate_truncated`). `print(fit)` lists the trials that use the common mean. In the HF example, DAPA-HF and EMPEROR-Reduced report no LVEF subgroups, so their own working means cannot identify all terms and the common mean is used for them.

Supply `mu_se` for known marginal covariate-summary SEs. Missing marginal variances use the working-law estimates. For complete information, supply `Sigma`, a trial-named list in the order **that trial's TE rows, then its augmented tilting basis h+ including the intercept**. It is the joint **influence covariance**, equal to trial size times the sampling covariance. The intercept row/column must be zero. Full Sigma bypasses working-control reconstruction for that trial. Matrix names, when supplied, must match the returned coordinate names exactly.

`jacobian_diagnostics=TRUE` reports scaled rank, singular values, conditioning and null directions for `J_m_theta` and `H_s`. With FALSE, detailed reports and conditioning warnings are skipped; necessary solver rank checks remain active. `fit$diagnostics$identification` always summarizes the moment-Jacobian rank: one row for the common CATE, or one row per trial with MVLP, where every trial must reach full rank.

`singularity_method` controls singular systems:

* `"none"`: stop with a diagnostic-bearing `cima_singularity` error. This is the default with Jacobian diagnostics enabled.
* `"minimum-norm"`: use a Moore-Penrose solution in the original coefficient coordinates. This is the default when Jacobian diagnostics are disabled; it adds no penalty or tuning parameter. Minimum coefficient norm is parameterization dependent.
* `"ridge"`: regularize a singular system in scaled coordinates, using `control$ridge_strength=1e-8` by default. GMM adds the dimensionless penalty to the column-normalized weighted Gram matrix; H_s adds it after diagonal normalization. Changing a covariate's units therefore does not change fitted effects through an arbitrary absolute ridge value. The applied strength and scales are returned in `fit$regularization`.

An explicit method overrides the conditional default. Regularization is not evidence of identification. When a singular system is regularized, the package returns the selected point solution but withholds ordinary covariance, SEs and Wald intervals; `inference_status` explains this. Separate fixed-operator sensitivity calculations are numerical diagnostics, not sampling covariance for an unidentified estimand. Contradictory calibration targets and infeasible Q support remain errors under every method.

`tilting_diagnostics=FALSE` by default. When enabled, `diagnostics$sufficiency` implements Appendix A.4.1 under unweighted Q: it projects each subgroup indicator and indicator-times-CATE-basis term onto h+. It reports `R_s`, residual norms and unresolved columns. This is a sufficient span check; failure does not disprove A6, and the diagnostic cannot verify population support dominance. Skipped diagnostics return NULL.

## Time and target subgroups

Time modeling is always opt-in. With `time_indexed=TRUE`, use, for example, `~ factor(Time) * (x + z)` for separate horizon coefficients, or `~ factor(Time) + x + z` for shared effect modification. `target_times` selects observed horizons; the package does not extrapolate to unreported times. A formula without Time explicitly pools across horizons.

Repeated horizons within the same trial require a complete joint `Sigma` including cross-time covariance. Marginal arm reports cannot identify that covariance. `variance=FALSE` permits point estimation without it for a one-step common-CATE fit. This requirement also applies to pooled models with repeated reports. Target subgroup functions can define joint subgroups; their effects and all cross-subgroup/cross-time covariances are returned together, with pointwise Wald intervals. With MVLP, every trial must identify all CATE terms, including time terms, from its own reports; each horizon and target subgroup is then pooled separately.

## Migration, data and development

Canonical arguments now use `data_agd`, `formula_cate` and `formula_tilting`; the original camel-case aliases remain accepted. TE/SE-only input is insufficient for the requested variance reconstruction: add arm reports. The old effect-only `V` argument is replaced by joint `Sigma`; use `W` for a custom GMM weight. The old exported implementation helpers (`gmmFun`, `tiltingModel`, `vcovFun`) have been replaced by the documented diagnostics, preparation function, and standard `coef`, `vcov`, `predict` methods.

The datasets are stored as `.rda` files in `data/` and load with `data(dataHF)` and `data(sumstatsPULSE)`. Identical `.rds` copies are in `inst/extdata` and are installed under `system.file("extdata", ..., package="CIMAgD")`. Examples and tests depend only on these packaged data; no external raw file or data-creation script is needed.

```r
devtools::test()
# Or build the source package and run R CMD check --no-manual.
```

The [news file](NEWS.md) records the changes of every version; the [validation report](inst/doc/validation.md) records the checks against the current version. The package implements the main estimator and Appendices A.1, A.3, A.4.1, A.6.1, A.6.3 and A.7 of the paper. Indirect treatment comparisons (Section 2.4), relative effects (A.2), the misspecification-robust variance (A.6.2) and the conditional arm-mean estimator (A.8) are not implemented; A.8-type working control means are used only for covariance reconstruction.
