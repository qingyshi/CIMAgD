# CIMAgD 0.1.3

## Binary CATEs outside [-1, 1]

* A fitted linear binary CATE that leaves [-1, 1] at some covariate values no longer stops `CIMA()`. A linear CATE has no global bound, so it can extrapolate beyond [-1, 1], for example at the extremes of a continuous covariate. Such individual values are not risk differences, but averages of the CATE over the target population, such as the ATE and target subgroup effects, can still be valid risk differences. The fit is returned with a caution, issued as a warning, stored in `fit$cautions` and shown by `print()`.
* `fit$diagnostics$cate_range` gives the range of every fitted CATE (one per trial for MVLP) on Q and on a separate target sample, with the share of points outside [-1, 1].
* A transported binary effect (pooled or trial-specific) outside [-1, 1] gets a separate caution, because an averaged effect outside [-1, 1] is not a risk difference.
* `predict()` warns when a predicted binary CATE leaves [-1, 1].

## Working control-risk regression (A.6.3)

* Checked against the paper. The inverse-variance working control fit with its CATE-compatibility bounds, the working joint covariance and the variance anchoring agree with it. Results are unchanged whenever the fitted CATE stays in [-1, 1] on Q, as in the HF example.
* Where the CATE leaves [-1, 1], no pair of working risks has that difference, so the paper's bounds `max(0, -g) <= gamma0 <= min(1, 1 - g)` are empty. This was the reason for the former stop. The working law now uses the CATE truncated to [-1, 1]. The bounds still apply wherever |g| <= 1. Elsewhere the working risks are the compatible pair closest to the CATE: (0, 1) where g > 1 and (1, 0) where g < -1. All working risks lie in [0, 1], so the Bernoulli variances are valid and the reconstructed covariance is positive semidefinite.
* If no working mean in the chosen basis satisfies the bounds, the reconstruction no longer stops. The unconstrained inverse-variance fit is projected onto the admissible risks at each point of Q, and the fit is flagged with infeasible risk bounds. Its `infeasibility` element gives the reason.
* `fit$variance$working_control` has a new column, `cate_truncated`: the share of each trial's tilted law at which the working CATE was truncated. Each trial's `control` element also records `cate_truncation` (shares on Q and under the tilted law, and the CATE range), `projected` and `infeasibility`.

## Automatic working control selection

* The automatic choice between the trial-specific and common working control means is kept. Its issues now include infeasible risk bounds. The order of severity is: estimation failure, unidentified working terms, ill-conditioning, infeasible risk bounds, active risk bounds, and zero residual variance.
* The common working mean now replaces a flagged trial-specific fit only when it is strictly more stable. A tie keeps the trial-specific mean, which needs no transportability of control risks across trials (A.6.3).
  * Previously a tie moved the trial to the common mean. This matters when the CATE approaches or leaves [-1, 1], because that constrains the risk bounds of both candidate means alike.
  * Trials whose common fit resolves their issues are unaffected, for example DAPA-HF and EMPEROR-Reduced in the HF example.
* CATE truncation is not an issue of either candidate, since both use the same CATE.
* The reconstruction now stops only when every candidate working fit fails outright.

## GMM weight conditioning

* Reconstruction and Hansen two-step weights now record `weight_condition`: the scaled condition number of every inverted covariance on its range. Exactly redundant directions get zero weight and do not count; the existing `condition` still includes them.
* When `weight_condition` exceeds the new numerical control `weight_condition_limit` (default 1e5), the fit is returned with a caution, issued as a warning, stored in `fit$cautions` and shown by `print()`. `Inf` disables the caution. Ridge-regularized weights are already reported as regularized and get no second caution.
* Nearly redundant reports, such as an overall effect with exhaustive subgroup partitions, make the inverted covariance nearly singular. Its inverse then puts extreme weight on the nearly redundant directions. When the linear CATE does not fit all reports, the second-stage estimate can move far from the one-step fit.
* The default limit comes from 30 simulated data sets with five trials, each reporting an overall effect and three binary partitions, and a misspecified linear CATE. Every second-stage estimate that moved more than three one-step SEs exceeded the limit, and no estimate below it moved more than 2.5 SEs. The HF weights have condition numbers of about 1e3 and get no caution.

# CIMAgD 0.1.2

## GMM weighting

* `CIMA()` now offers four GMM weightings: one-step (the default), a user-supplied `W` (still one-step), reconstruction (new), and Hansen two-step (renamed).
* Renamed `gmm_method = "two-step"` to `"Hansen two-step"`. It is Hansen's two-step GMM, which refits with the inverse of the estimated full moment sampling covariance. The new name distinguishes it from other two-step procedures, such as the two-step GMM for mixed data in the sister package CINMA. `gmm_method = "two-step"` now stops with a message giving the new name.
* Added `gmm_method = "reconstruction"`. It refits from the one-step pilot with the inverse of every trial's full covariance of its reported effects: the effect block of the A.6.3 reconstruction, or of a supplied `Sigma`. The weight is on the same `n_s` scale as the one-step weight `1/(n_s seTE^2)` and has the same diagonal, but it adds the within-trial correlations between overlapping overall and subgroup reports that the one-step weight ignores. Unlike the Hansen weight, it contains no Q or covariate-summary uncertainty and is block diagonal by trial, also for MVLP.
* Like the Hansen two-step, the reconstruction weight removes exactly redundant covariance directions with a range inverse, stops on informative zero-variance directions (for example zero reported SEs) unless `singularity_method = "ridge"`, is held fixed in the final variance and in copula bootstrap refits, and needs the covariance even with `variance = FALSE`.
* With `gmm_method = "one-step"`, a supplied `W` is the final weight. With `"reconstruction"` or `"Hansen two-step"`, it replaces only the weight of the first-stage pilot fit, as for the earlier two-step method.
* `fit$gmm$weighting` names the weighting used: `"one-step"`, `"user-supplied W (one-step)"`, `"reconstruction"` or `"Hansen two-step"`, and `print()` reports it. `fit$gmm$reconstruction` records the reconstruction weight, its covariance, rank, inversion method and the condition number of every trial's effect covariance. `fit$gmm$optimal` still records the Hansen weight, now also with its condition number.
* Reports that combine an overall effect with exhaustive subgroup partitions are nearly linearly dependent, so inverse-covariance weights can be unstable. The recorded condition numbers show how close to singular the inverted covariances are; in the HF example they are about 1e3.

## Package organization

* This `NEWS.md` replaces `inst/doc/version.md` as the version history.
* `README.md` is the only README; `README.Rmd` was removed.
* `data/` holds only the `.rda` datasets. The `.rds` copies are kept only in `inst/extdata` (the identical duplicates in `data/` were removed), and `.Rbuildignore` no longer needs entries for them.
* The README introduces the sister package [CINMA](https://github.com/qingyshi/CINMA), which extends CIMAgD to network meta-analysis.

# CIMAgD 0.1.1

This version (2026-11-16) follows the November 2026 version of the paper. The statistical scope is the main linear-basis estimator and Appendices A.1, A.3, A.4.1, A.6.1, A.6.3 and A.7. Indirect treatment comparisons (Section 2.4), relative effects (A.2), the misspecification-robust variance (A.6.2) and the conditional arm-mean estimator (A.8) are intentionally not implemented; A.8-type working control means are used only for the A.6.3 covariance reconstruction.

## Check against the updated theory

* Rechecked the normalized tilting representers, linear-basis GMM, moment, tilting and summary Jacobians, Q and trial influence functions, A.6.1 variance, target/Q reuse, subgroup and time-indexed target effects, and the A.6.3 working covariance and variance anchoring against the paper. They agree with it and are numerically unchanged for the common method.
* The paper's new material is the misspecification-robust variance (A.6.2, not implemented), pooling of trial-specific transported effects (A.7), and the common working control mean in A.6.3.
* Updated appendix references in help pages, comments, method labels and the README to the paper's current numbering: covariance reconstruction is A.6.3 and conditional arm means are A.8.

## Minimum-variance linear pooling (A.7)

* Added `method = c("common", "MVLP")` to `CIMA()`. `"common"` remains the default and is unchanged. The argument is placed after `gmm_method`, so positional calls up to `gmm_method` are unaffected; later arguments are normally named. Both methods use the same input format.
* `"MVLP"` fits a separate CATE for every trial from that trial's moments only, marginalizes each over the same target sample, and pools the trial-specific transported effects with weights `V^{-1} 1 / (1' V^{-1} 1)` and variance `1 / (1' V^{-1} 1)`.
* The trial-specific parameters are stacked with a block-diagonal moment Jacobian and weight. This reproduces the separate trial-specific GMM fits exactly and lets the existing influence-function code return the joint covariance V of the trial-specific effects, including the shared target and Q terms of A.7 (or their combined contribution when Q reuses the target sample). Copula bootstrap replaces the analytic Q component for the trial-specific effects before pooling.
* Every target estimand, i.e., the overall effect and each target subgroup at each horizon, is pooled with weights from its own trial-by-trial covariance block. The joint covariance of the pooled estimates is `L' V L` for the fixed pooling map `L`, because estimating the weights has no first-order effect.
* Identification is checked per trial: each trial's moment Jacobian must have full column rank, and a singular trial stops the fit with a `cima_singularity` error naming that trial unless a singularity method is chosen. `diagnostics$identification` reports the rank and conditioning of every trial.
* Default one-step weights are inverse `n_s * seTE^2`, with the identity fallback decided within each trial. A supplied `W` contributes its trial-diagonal blocks. Two-step GMM (now `"Hansen two-step"`) inverts each trial's own moment covariance block.
* The pooling weights require V, so MVLP computes the covariance even with `variance = FALSE` and then withholds it. A singular V stops the fit unless a singularity method is chosen; then Moore-Penrose weights are used and Wald inference is withheld.
* Output: `target$estimates` and `target$vcov` hold the pooled effects; `target$trial_estimates` (with pooling weights) and `target$trial_vcov` hold the trial-specific transported effects; `pooling` holds the weights for each estimand; `ATE$by_trial` lists the trial-specific overall effects. `coef()` returns a term-by-trial matrix, `predict()` a column per trial, and `vcov(fit, type = "trial")` the trial-specific covariance. `CATE$theta` and `vcov(fit)` use stacked `trial:term` names.

## Automatic working control mean for covariance reconstruction (A.6.3)

* Each trial first fits its trial-specific working control mean, as before. The fit is flagged when it fails, drops unidentified working terms, has a weighted design with scaled condition number above `control$condition_limit`, needs active risk bounds, or (continuous outcomes) estimates a zero residual variance.
* For a flagged trial only, a common working mean is fitted to the reported control means of all trials, each aggregated under its own tilted law and weighted by inverse squared SEs. It keeps the receiving trial's working basis, its CATE-compatibility bounds and its residual-variance reports. The common fit is used when its issues are no more severe, compared in the order failure, unidentified terms, conditioning, bounds, residual variance; otherwise the trial-specific fit is retained. With a single trial, no common fit is attempted.
* This is automatic rather than a user option and applies to both methods. With MVLP the CATEs remain strictly trial-specific, but the working mean may borrow information from other trials because it only approximates missing covariances. The variance remains a working approximation in either case.
* `variance$working_control` records the model, detected issues and reason for every trial, and `print()` lists trials that use the common mean. In the HF example, DAPA-HF and EMPEROR-Reduced, which report no LVEF subgroups, now use the common working mean; point estimates are unchanged.

## Other changes

* Corrected the README's HF `mu` vectors: the proportions with a history of heart-failure hospitalization are now .261 for DELIVER and .274 for DAPA-HF, as implied by `dataHF` (previously .405 and .474). The packaged data are unchanged. The README no longer states that the HF summaries disagree with the event-analysis denominators beyond rounding.
* `print()` shows the moment-Jacobian rank from the solver even when detailed diagnostics are disabled.
* Added tests for MVLP and for the automatic working control mean; the HF test uses the corrected summaries.

# CIMAgD 0.1.0

The 0.1.0 version had an initial revision (2026-10-16) and an update (2026-10-18), both without a version change. The statistical scope is the main linear-basis estimator and Appendices A.1, A.3, A.4.1, A.6.1 and A.6.3 of the paper.

## Update of 2026-10-18: diagnostics and singular-system handling

* Added `jacobian_diagnostics=TRUE` to `CIMA()`. Setting it to FALSE omits detailed Jacobian reports and conditioning warnings; the solver still performs necessary numerical rank checks.
* Added `singularity_method`, accepting `"none"`, `"minimum-norm"` and `"ridge"`. Its default is `"none"` when Jacobian diagnostics are enabled and `"minimum-norm"` otherwise. An explicit choice always takes precedence. `"none"` stops on singularity.
* Minimum-norm uses Moore-Penrose solutions in the original parameter coordinates. It is the default when diagnostics are disabled because it introduces neither a penalty parameter nor shrinkage in estimable directions. Minimum coefficient norm depends on the chosen parameter units.
* Ridge is applied only when a system is numerically singular. For GMM, write `A = chol(W) J_m_theta`, `D = diag(sqrt(colSums(A^2)))`, and `A_star = A D^{-1}`. The solve uses `(A_star' A_star + lambda I)^{-1} A_star'`, mapped back through `D^{-1}`. Equivalently, the unscaled Gram penalty is `lambda D^2`, so rescaling a nonzero basis column does not change fitted effects. `control$ridge_strength=1e-8` is dimensionless relative to unit column information. Zero columns receive unit numerical scale and coefficient zero.
* For H_s, ridge is applied after diagonal congruence scaling, equivalent to adding `lambda * diag(diag(H_s))` for nonzero columns. Newton stabilization still solves the original calibration equations: it does not silently turn contradictory reported moments into approximate matches. Incompatible redundant targets and infeasible support remain errors.
* Regularization selects a numerical solution; it does not establish the paper's full-rank identification assumptions. If a singular CATE/tilting system or informative singular optimal-weight system is regularized, ordinary covariance, SEs and Wald intervals are withheld. Fixed-operator numerical sensitivity covariance is retained separately, explicitly labeled as non-inferential. Use an identifiable formulation to obtain the paper's standard inference.

## Update of 2026-10-18: optional sufficient-span diagnostic

* Added `tilting_diagnostics=FALSE`. Enabling it computes the Q-based projection diagnostic in Appendix A.4.1. Skipped diagnostics return NULL and are not printed as a successful check. Residual directions identify what the tilting summaries do not preserve automatically; they do not disprove A6.

## Update of 2026-10-18: Gaussian copula inputs and marginal families

* Added `copula_summary(n, marginals, correlation=NULL, label=NULL)`, with named marginal lists as a concise input format. Existing marginal tables and the earlier single-source summary format remain supported.
* Added Gamma, Beta, lognormal and exponential margins to normal and Bernoulli margins. Means and SDs can specify normal, Gamma, Beta and lognormal margins. Native distribution parameters are also supported where appropriate. The SD is the distribution's SD, not the SE of its estimated mean.
* Correlations remain latent Gaussian correlations. Marginal parameter validation, probability-integral transformations and numerically stable tail calculations now cover all supported families.
* Plugin uncertainty conditions on the supplied parameters and uses n iid draws. Parametric bootstrap simulates n source observations, refits marginal parameters and latent dependence, then refits downstream estimation under the assumed Gaussian copula model. Neither method requires a sampling covariance matrix for the supplied point estimates.
* Refit rules are explicit: sample mean/SD for normal; sample proportion for Bernoulli; moment matching for Gamma and Beta; arithmetic moment matching for arithmetic lognormal inputs or log-scale moments for meanlog/sdlog inputs; inverse sample mean for exponential rate. Continuous latent correlations use transformed Gaussian scores, continuous/Bernoulli pairs use conditional probit likelihood, and Bernoulli pairs use threshold likelihood. These rules define the propagated uncertainty; unavailable original estimator-specific uncertainty is not inferred.

## Update of 2026-10-18: optional two-step GMM

* Added `gmm_method="one-step"` by default and `"two-step"` (renamed `"Hansen two-step"` in 0.1.2) as an option. The second-stage weight uses the estimated covariance of the complete moment vector, including trial effect/summary cross-covariances and the combined Q influence from Appendix A.6.1.
* Covariance reconstruction is required for two-step weighting even when final variance reporting is disabled. At the second-stage coefficients, the final influence covariance is recomputed using the fixed second-stage weight.
* Singular covariance directions that contain no parameter information are omitted using a range inverse. Informative zero-variance directions are not silently discarded: they require a one-step fit or an explicit ridge choice. The returned GMM record includes both stages, covariance rank, inversion method and any ridge strength.
* With copula bootstrap, the pilot's Q moment covariance comes from refitted copulas, replacing the analytic integration-sample Q term. The second-stage weight is held fixed in subsequent bootstrap coefficient fits. Under valid population GMM moments, estimating this weight has no first-order effect; this avoids nested bootstrap computation. Trial and independent-target variance components remain analytic.

## Update of 2026-10-18: computation

* Cached common tilting bases and repeated subgroup indicators, reused the CATE basis for exact Q/target reuse, and removed repeated tall-matrix rank decompositions where an existing decomposition suffices. The optional span diagnostic avoids allocating its large residual matrices by default. No convergence tolerance, covariance term or bootstrap refit is removed to obtain a speed improvement.

## Initial revision of 2026-10-16

* Relative to 0.0.1, this revision introduced normalized subgroup representers, modular input validation, linear-basis GMM, joint Q/trial/target variance propagation, A.6.3 working-control covariance reconstruction, subgroup and optional time-indexed effects, single-source copula propagation, packaged HF/PULSE data, and tests against the paper's formulas. Legacy main-function argument aliases were retained; the effect-only covariance argument and exported implementation helpers were retired. The 2026-10-18 update supersedes the initial diagnostic defaults and extends numerical solving and copula support.
