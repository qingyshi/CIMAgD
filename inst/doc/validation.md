# Validation of CIMAgD 0.1.2

Date: 2026-11-30. Platform: R 4.5.2, macOS arm64. This report validates version 0.1.2, described in the [news file](../../NEWS.md), against the November 2026 version of the paper. The checks of 0.1.1, which introduced MVLP and the automatic working control mean, are retained below because their tests still run.

## Results

`devtools::test()` passes. The installed-package test run reports **59 test blocks / 422 passing expectations**, with zero failures, warnings or skips. `R CMD build` succeeds, and `R CMD check --no-manual CIMAgD_0.1.2.tar.gz` completes with **Status: OK**. The check covers installation, namespace loading, R code, documentation, examples, data, the news file and tests. Remote repository indexes were not queried; installed dependencies sufficed. PDF-manual compilation is excluded by `--no-manual`.

## Checks of version 0.1.2

| News entry | Validation and result |
|---|---|
| Reconstruction weighting | For two trials, each trial's weight block equals the inverse of the effect block of its reconstructed joint covariance at the one-step pilot, and the weight is zero across trials. That covariance has diagonal `n_s * seTE^2`, the one-step variances, and nonzero within-trial correlations. Coefficients solve the weighted normal equations, the final covariance equals the sandwich at the final coefficients with the fixed weight, and a point-only fit returns the same coefficients. A supplied `Sigma` contributes its effect block. With MVLP, each trial's weight inverts its own reconstructed covariance and its coefficients solve its own weighted normal equations. Copula bootstrap holds the weight fixed. |
| Zero-variance reports | Reports with zero SEs stop reconstruction weighting with an explicit message; informative zero-variance directions name the trial. |
| Hansen two-step | The renamed method reproduces the former two-step checks: second-stage weights invert the pilot moment covariance, coefficients satisfy the weighted normal equations, the final covariance is the complete sandwich, redundant directions are removed without ridge, and copula-bootstrap weights use refitted moments. MVLP inverts each trial's own block. `gmm_method = "two-step"` stops with a message naming `"Hansen two-step"`. |
| Four weighting labels | `fit$gmm$weighting` is `"one-step"`, `"user-supplied W (one-step)"`, `"reconstruction"` or `"Hansen two-step"`, and `print()` reports it. A supplied `W` with one-step is the final weight in a one-step fit; with reconstruction it is the pilot weight only. Unknown methods are rejected. |
| Package organization | `NEWS.md` parses as package news with versions 0.1.2, 0.1.1 and 0.1.0 and is included in the built package. `inst/doc/version.md` and `README.Rmd` were removed. The built package contains only `.rda` files in `data/` and the `.rds` copies in `inst/extdata`; the removed `data/*.rds` files were byte-identical to them, and the HF test checks that the `.rda` objects equal the installed `.rds` copies. |
| Documentation | Roxygen help regenerated; package check finds no missing help, usage mismatches or invalid examples. |

The focused tests are in `test-weighting.R`, which replaces `test-two-step.R`.

## Checks retained from version 0.1.1

| Entry | Validation and result |
|---|---|
| Theory check | Exact linear coefficient recovery, numerical normalized-ratio and summary derivatives, the A.6.3 covariance oracle that enumerates every (X,A,Y) state, Q/trial/target cross terms, regularization and copula propagation still pass. |
| MVLP equals separate fits | For each of two trials, MVLP coefficients, transported overall and subgroup effects, and their covariance blocks agree with a separate single-trial fit to 1e-10. Trial influence terms are block diagonal across trials; the shared Q terms couple them. |
| A.7 covariance and pooling | The trial-specific covariance equals the A.7 expression assembled independently from the target, Q and trial influence functions when Q reuses the target, and the sum of the target, Q and trial components when they are independent. For each estimand, weights equal `V^{-1} 1 / (1' V^{-1} 1)` and sum to one, the pooled estimate equals the weighted trial-specific estimates, the pooled variance equals `1 / (1' V^{-1} 1)`, and the joint pooled covariance equals `L' V L`. |
| MVLP special cases | Single-trial MVLP reproduces the common fit with unit weights. Point-only MVLP returns the same pooled estimates and weights with NA covariance. Continuous and time-indexed fits (with complete Sigma) pool each horizon. Copula bootstrap MVLP preserves the component and pooling identities. |
| Per-trial identification | When one trial reports subgroups for a single covariate, MVLP stops with a `cima_singularity` error naming that trial and its rank, while the common fit remains identified. Minimum-norm regularizes only the singular trial and withholds Wald inference. On the HF data, MVLP with LVEF in the CATE stops at DAPA-HF (rank 3 of 4). |
| Automatic working control | Stable trial-specific fits are retained. A trial whose own working mean cannot identify a term switches to the common fit, which equals an independent inverse-variance weighted least-squares oracle; active risk bounds switch to an interior common fit; a failing common fit leaves the trial-specific fit in place; infeasible risks stop with an explicit message; a single trial never attempts a common fit. |
| README summaries | The HF test asserts that the binary summaries in the README's `mu` equal the `dataHF` subgroup proportions to three decimals. |

The simulation regression test retains 60 seeded binary replicates. Its tolerances are maximum coefficient bias below .02, target-effect bias below .012, empirical-to-estimated target variance ratio between .5 and 1.8, and pointwise coverage at least .83. This is a regression test, not a large simulation study establishing coverage or efficiency.

## Full-size HF example

The benchmark uses 50,000 PULSE copula draws, four trials, target=Q, seed 20261016 and the README's summaries. The common CATE uses `~ LVEF + preHHF + diabetes`; MVLP uses `~ preHHF + diabetes`, because DAPA-HF and EMPEROR-Reduced report no LVEF subgroups. The user-supplied weight is the identity, for illustration only.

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

The one-step and Hansen two-step results equal those of 0.1.1. Different weightings give different estimates when the linear CATE does not match all reported moments exactly. All eight intervals overlap substantially, and the one-step common result still rounds to the paper's Table 3 (-0.034; -0.045, -0.024).

The scaled condition numbers of the inverted covariances are about 1e3. For reconstruction weighting with the common CATE they are 1971 (EMPEROR-Preserved), 2621 (DELIVER), 1369 (DAPA-HF) and 1348 (EMPEROR-Reduced); for the common Hansen weight 2687. They reflect the near linear dependence of an overall report and exhaustive subgroup partitions within each trial. This is far from numerical singularity but is the reason inverse-covariance weights should be checked before use. Single fits take about 0.7 to 1.2 seconds.

Time=1 and the illustrative PULSE n=50000 remain documented example conventions. All 42 HF reports and PULSE numerical summaries are retained.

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

Regularization selects a numerical solution without establishing identification; ordinary Wald inference is withheld for singular systems. The sensitivity covariance is not a substitute. Bootstrap uncertainty assumes the Gaussian copula model and the documented marginal/dependence refitting rules; it cannot recover the sampling behavior of an unknown original summary estimator. Fixed second-stage weights, in the bootstrap and in the final variance, use first-order equivalence under valid population GMM moments, not misspecification-robust inference.

Arm-report covariance reconstruction is a working approximation for complete-outcome randomized-trial reports, not exact inference for arbitrary adjusted or censored effects. The reconstruction weight inherits this approximation. The common working control mean borrows control-arm information across trials as a working model only; it does not change either CATE estimator, and the variance remains an approximation. Continuous reconstruction assumes constant conditional residual variance within each arm. Repeated horizons require complete joint Sigma; partial Q/target overlap is outside the exact-reuse/independence cases.

MVLP relies on A1p and A2p, which aggregate data cannot verify, and on identification within every trial. Pooled subgroup effects additionally require the subgroup version of A1p. Minimum-variance weights can be negative when trial-specific effects are strongly correlated.

Indirect treatment comparisons (Section 2.4), relative effects (A.2), the misspecification-robust variance (A.6.2) and the conditional arm-mean estimator (A.8) are not implemented; A.8-type working control means are used only for covariance reconstruction.
