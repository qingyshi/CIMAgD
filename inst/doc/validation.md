# Validation of CIMAgD 0.1.3

Date: 2026-12-01. Platform: R 4.5.2, macOS arm64. This report validates version 0.1.3, described in the [news file](../../NEWS.md), against the November 2026 version of the paper (`CIMA_v11.tex`). The checks of 0.1.1 and 0.1.2 are retained below because their tests still run.

## Results

`devtools::test()` passes. It reports **66 test blocks and 530 passing expectations**, with no failures, warnings or skips.

`R CMD build` succeeds, and `R CMD check --no-manual CIMAgD_0.1.3.tar.gz` completes with **Status: OK**. The check covers:

* installation and namespace loading;
* R code, documentation and examples;
* data, the news file and tests.

Remote repository indexes were not queried; the installed dependencies were enough. `--no-manual` excludes compiling the PDF manual.

## Checks of version 0.1.3

| News entry | Validation and result |
|---|---|
| Caution instead of stop | One test trial reports no effect for z <= 0 and a risk difference of .7 for z > 0. Its linear CATE leaves [-1, 1] on 3.49% of Q (z > 3.7). `CIMA()` returns the fit with one warning, which is also stored in `cautions` and printed. The ATE equals the target average of the extrapolating CATE, with ordinary Wald inference. `diagnostics$cate_range` reproduces the CATE range and the share outside [-1, 1]. A point-only fit gives the same coefficients and a caution without the reconstruction clause. `predict()` returns unchanged values and warns only for predictions that extrapolate. |
| Averaged effects outside [-1, 1] | With a separate target near z = 4, where every target CATE exceeds 1, a second caution names the transported overall effect (1.03). The first caution then no longer calls the averages valid. |
| Truncated working law | Where the CATE leaves [-1, 1], the working risks are (0, 1) for g > 1 and (1, 0) for g < -1, with zero Bernoulli variance. Elsewhere the working control mean is the linear fit, and the working risk difference equals the CATE to 1e-12. The truncated share is recorded on Q and under the tilted law. Reconstructed covariances are positive semidefinite, including for a CATE outside [-1, 1] everywhere. |
| Infeasible risk bounds | An intercept-only working mean cannot meet bounds implied by risk differences of +.6 and -.6 by x. The fit is no longer an error. It equals the unconstrained inverse-variance fit (checked against `lm.wfit`) projected onto each point's admissible interval, is flagged with infeasible risk bounds, and keeps all risks in [0, 1]. Only working fits that fail outright in every candidate stop the reconstruction. |
| Strict selection | A common fit with the same issues as the trial-specific fit is a tie, and the tie keeps the trial-specific fit. A strictly more stable common fit is still chosen, both in the unit test that resolves active risk bounds and for the HF trials without LVEF subgroups. With MVLP, only the extrapolating trial's working CATE is truncated, and the caution names only that trial. |
| Weight conditioning | `weight_condition` equals the condition number of the scaled covariance that each weight inverts (checked by eigenvalues), and it ignores an exactly duplicated report, which gets zero weight. The binary fixture's reconstruction weights (about 4e4) are not cautioned under the default limit 1e5. A limit of 1e4 cautions both trials by name without changing the fit. The Hansen weight for the same reports (6.6e5) is cautioned, and `Inf` disables the caution. One-step fits and ridge weights, which are already reported as regularized, get no weight caution, and a limit below 1 is rejected. Existing Hansen tests on the fixtures, at 3e5 to 6.6e5, now expect the caution. |
| HF example | No truncation and no caution: all fitted CATEs lie between -0.11 and 0.01 on Q, and all weight condition numbers are below 3e3. The working control choices are the same as in 0.1.2, and all eight benchmark rows below are unchanged. |
| Documentation | Roxygen help was regenerated. `NEWS.md` parses with versions 0.1.3, 0.1.2, 0.1.1 and 0.1.0. |

The focused tests are in `test-extrapolation.R` (new) and `test-control.R`.

An additional informal check, outside the test suite, used five simulated trials resembling the paper's simulation:

* The true CATE is a difference of expit risks with strong effect modification by a normal covariate.
* Each trial reports an overall effect and three binary partitions.

All six combinations of method (common, MVLP) and weighting (one-step, reconstruction, Hansen two-step) returned results with a caution, with 0.1% to 4% of Q truncated; version 0.1.2 stopped for all six. The common Hansen two-step fit was unstable (ATE .40 against about .21 for the other five). This is the known instability of inverse-covariance weights: the scaled condition number of its moment covariance was 8.4e5, because each trial's overall report is nearly redundant with its exhaustive partitions. It is unrelated to the truncation, since the pilot truncated only 0.55% of Q. Without the redundant strata, the condition number was 14 and the Hansen ATE .21. Both Hansen fits now also get the weight-conditioning caution.

The default `weight_condition_limit` comes from 30 such data sets, 15 seeds each with strong and mild effect modification. For each, the second-stage estimate's shift from the one-step estimate was measured in one-step SEs.

| Weighting | Condition numbers | Cautioned at 1e5 | Shifts above 3 SEs (all cautioned) | Largest shift below the limit |
|---|---|---:|---:|---:|
| Reconstruction (largest trial) | 4.0e3 to 1.4e6 | 8 of 30 | 2 | 2.4 SEs |
| Hansen two-step | 7.5e4 to 1.6e7 | 28 of 30 | 12 | 1.7 SEs |

A high condition number is necessary for these failures but not sufficient. The test fixtures have condition numbers up to 6.6e5 and correctly specified CATEs, and their estimates stay stable.

## Checks retained from version 0.1.2

| Entry | Validation and result |
|---|---|
| Reconstruction weighting | For two trials, each trial's weight block equals the inverse of the effect block of its reconstructed joint covariance at the one-step pilot, and the weight is zero across trials. That covariance has diagonal `n_s * seTE^2`. Coefficients solve the weighted normal equations, and the final covariance is the sandwich with the fixed weight. A supplied `Sigma` contributes its effect block. With MVLP, each trial's weight inverts its own reconstructed covariance. Copula bootstrap holds the weight fixed. |
| Zero-variance reports | Zero SEs stop reconstruction weighting with an explicit message naming the trial. |
| Hansen two-step | The renamed method reproduces the former two-step checks, and MVLP inverts each trial's own block. `gmm_method = "two-step"` stops with a message naming `"Hansen two-step"`. |
| Four weighting labels | `fit$gmm$weighting` is `"one-step"`, `"user-supplied W (one-step)"`, `"reconstruction"` or `"Hansen two-step"`, and `print()` reports it. A supplied `W` is the final weight of a one-step fit and only the pilot weight otherwise. |
| Package organization | The built package contains `NEWS.md`, only `.rda` files in `data/`, and the `.rds` copies in `inst/extdata`. The HF test checks that the `.rda` objects equal the installed `.rds` copies. |

## Checks retained from version 0.1.1

| Entry | Validation and result |
|---|---|
| Theory check | These checks still pass: exact linear coefficient recovery, numerical normalized-ratio and summary derivatives, the A.6.3 covariance oracle that enumerates every (X,A,Y) state, the Q/trial/target cross terms, regularization and copula propagation. |
| MVLP equals separate fits | For each of two trials, the MVLP coefficients, transported overall and subgroup effects, and their covariance blocks agree with a separate single-trial fit to 1e-10. |
| A.7 covariance and pooling | The trial-specific covariance equals the A.7 expression assembled independently. For each estimand, the weights equal `V^{-1} 1 / (1' V^{-1} 1)`, the pooled variance equals `1 / (1' V^{-1} 1)`, and the joint pooled covariance equals `L' V L`. |
| MVLP special cases | Single-trial MVLP reproduces the common fit. Point-only, continuous, time-indexed and copula bootstrap MVLP fits preserve the pooling identities. |
| Per-trial identification | MVLP stops with a `cima_singularity` error that names a trial lacking identification, while the common fit remains identified. On the HF data, MVLP with LVEF in the CATE stops at DAPA-HF (rank 3 of 4). |
| Automatic working control | Stable trial-specific fits are retained. A trial whose own working mean cannot identify a term switches to the common fit, which equals an independent inverse-variance weighted least-squares oracle. Active risk bounds switch to an interior common fit. A failing common fit leaves the trial-specific fit in place. A single trial never attempts a common fit. |
| README summaries | The HF test asserts that the binary summaries in the README's `mu` equal the `dataHF` subgroup proportions to three decimals. |

The simulation regression test retains 60 seeded binary replicates. Its tolerances are:

* maximum coefficient bias below .02;
* target-effect bias below .012;
* empirical-to-estimated target variance ratio between .5 and 1.8;
* pointwise coverage of at least .83.

This is a regression test, not a large simulation study establishing coverage or efficiency.

## Full-size HF example

The benchmark uses 50,000 PULSE copula draws, four trials, target = Q, seed 20261016 and the README's summaries. The common CATE uses `~ LVEF + preHHF + diabetes`. MVLP uses `~ preHHF + diabetes`, because DAPA-HF and EMPEROR-Reduced report no LVEF subgroups. The user-supplied weight is the identity, for illustration only.

| Method | Weighting | Target risk difference | SE | 95% interval |
|---|---|---:|---:|---|
| Common | One-step | -0.03438889 | 0.00542982 | [-0.04503114, -0.02374665] |
| Common | User-supplied W (identity) | -0.03441230 | 0.00547352 | [-0.04514020, -0.02368440] |
| Common | Reconstruction | -0.03500987 | 0.00536346 | [-0.04552207, -0.02449768] |
| Common | Hansen two-step | -0.03489483 | 0.00533477 | [-0.04535078, -0.02443888] |
| MVLP | One-step | -0.03385666 | 0.00541168 | [-0.04446337, -0.02324996] |
| MVLP | User-supplied W (identity) | -0.03380238 | 0.00540034 | [-0.04438686, -0.02321790] |
| MVLP | Reconstruction | -0.03417591 | 0.00538817 | [-0.04473652, -0.02361529] |
| MVLP | Hansen two-step | -0.03419119 | 0.00538811 | [-0.04475170, -0.02363068] |

All eight rows equal those of 0.1.2; the one-step and Hansen two-step rows also equal those of 0.1.1. The fitted CATEs stay inside [-1, 1] on Q, so no working CATE is truncated and no caution is issued. All eight intervals overlap substantially, and the one-step common result still rounds to the paper's Table 3 (-0.034; -0.045, -0.024).

The scaled condition numbers of the inverted covariances are about 1e3:

* reconstruction weighting with the common CATE: 1971 (EMPEROR-Preserved), 2621 (DELIVER), 1369 (DAPA-HF) and 1348 (EMPEROR-Reduced);
* the common Hansen weight: 2687.

Single fits take about 0.7 to 1.3 seconds. Time = 1 and the illustrative PULSE n = 50,000 remain documented example conventions. All 42 HF reports and the PULSE numerical summaries are retained.

## Scope and limitations

| Paper component | Implementation |
|---|---|
| Main normalized tilting and linear-basis GMM | R/tilting.R, R/gmm.R, R/CIMA.R |
| One-step, user-supplied, reconstruction and Hansen two-step weightings | R/gmm.R, R/numerics.R, R/CIMA.R |
| A.1 subgroup and A.3 time-indexed target effects | R/target.R and basis construction in R/gmm.R |
| C2 / C3 Jacobian rank and conditioning, per trial for MVLP | R/diagnostics.R, R/numerics.R, R/gmm.R |
| A.4.1 sufficient-span projection under Q | diagnose_tilting() |
| A.6.1 combined Q and joint trial influences | R/vcov.R |
| A.6.3 trial-specific or common working control regression and covariance anchoring | R/control.R |
| A.7 trial-specific CATEs and minimum-variance linear pooling | R/gmm.R, R/target.R, R/numerics.R |
| Fixed-copula plugin and refitted parametric bootstrap | R/copula.R, R/bootstrap.R |
| Binary CATE range and weight-conditioning cautions | R/diagnostics.R, R/numerics.R, R/CIMA.R |

Regularization selects a numerical solution without establishing identification, so ordinary Wald inference is withheld for singular systems. The sensitivity covariance is not a substitute.

Bootstrap uncertainty assumes the Gaussian copula model and the documented marginal and dependence refitting rules. It cannot recover the sampling behavior of an unknown original summary estimator.

Fixed second-stage weights, in the bootstrap and in the final variance, rely on first-order equivalence under valid population GMM moments. They do not give misspecification-robust inference. Near-redundant reports can make inverse-covariance weights unstable. The conditioning caution is a heuristic screen: it flags nearly singular weights, but it cannot show whether a particular estimate has moved, so compare with the one-step fit.

Arm-report covariance reconstruction is a working approximation for complete-outcome randomized-trial reports, not exact inference for arbitrary adjusted or censored effects:

* The reconstruction weight inherits this approximation.
* Where a linear binary CATE leaves [-1, 1], the working law truncates it, which is a further working approximation.
* The common working control mean borrows control-arm information across trials as a working model only; it does not change either CATE estimator.
* Continuous reconstruction assumes constant conditional residual variance within each arm.
* Repeated horizons require a complete joint Sigma. Partial Q/target overlap is outside the exact-reuse and independence cases.

Individual binary CATE values outside [-1, 1] are extrapolations of the linear CATE, and the fit reports them as cautions. Averaged target effects are valid risk differences only when they lie in [-1, 1].

MVLP relies on A1p and A2p, which aggregate data cannot verify, and on identification within every trial. Pooled subgroup effects additionally require the subgroup version of A1p. Minimum-variance weights can be negative when trial-specific effects are strongly correlated.

Indirect treatment comparisons (Section 2.4), relative effects (A.2), the misspecification-robust variance (A.6.2) and the conditional arm-mean estimator (A.8) are not implemented. A.8-type working control means are used only for covariance reconstruction.
