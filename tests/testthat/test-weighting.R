test_that("Hansen two-step uses full pilot moment covariance and recomputes final variance", {
  a <- small_example("continuous",saturated=FALSE)
  a$data_agd$mean1[1] <- a$data_agd$mean1[1]+.02
  pilot <- do.call(CIMA,a)
  fit <- do.call(CIMA,c(a,list(gmm_method="Hansen two-step")))
  C <- pilot$variance$moment_covariance
  expect_equal(fit$gmm$optimal$covariance,C,tolerance=1e-12)
  D <- fit$CATE$J_m_theta; W <- fit$moments$W
  expect_equal(unname(W %*% C),diag(nrow(C)),tolerance=1e-6)
  expected <- solve(crossprod(D,W%*%D),crossprod(D,W%*%fit$data$TE))
  expect_equal(unname(coef(fit)),as.vector(expected),tolerance=1e-8)
  expect_lt(max(abs(crossprod(D,W%*%fit$moments$residual))),1e-6)
  expect_equal(fit$gmm$initial_theta,coef(pilot))
  expect_equal(fit$gmm$steps,2L)
  expect_equal(fit$variance$moment_covariance,
    fit$variance$Gamma_q/nrow(a$Q)+fit$variance$trial_moment_covariance,tolerance=1e-12)
  J <- -solve(crossprod(D,W%*%D),crossprod(D,W))
  expect_equal(vcov(fit),J%*%fit$variance$moment_covariance%*%t(J),ignore_attr=TRUE,tolerance=1e-8)
})

test_that("Hansen two-step handles redundant moments without arbitrary covariance ridges", {
  pilot <- fit_small()
  sigma <- matrix(0,9,9)
  sigma[1:5,1:5] <- tcrossprod(pilot$CATE$J_m_theta)
  fit <- fit_small(gmm_method="Hansen two-step",Sigma=list(s1=sigma))
  expect_equal(unname(coef(fit)),c(.1,.05,-.02),tolerance=1e-9)
  expect_lt(fit$gmm$optimal$rank,nrow(fit$data))
  expect_equal(fit$gmm$optimal$ridge,0)
  expect_false(fit$regularization$used)
  expect_true(all(is.finite(vcov(fit))))
  # The reconstructed (not supplied) covariance is nearly singular, which is cautioned.
  expect_warning(point <- fit_small(gmm_method="Hansen two-step",variance=FALSE),"nearly singular moment covariance")
  expect_equal(coef(point),coef(fit),tolerance=1e-10)
  expect_true(all(is.na(vcov(point))))
})

test_that("informative noiseless moments are not silently discarded", {
  ctl<-list(rank_tol=1e-9,condition_limit=1e8,singularity_method="none",ridge_strength=1e-8)
  expect_error(optimal_weight(diag(c(1,0)),diag(2),ctl),"informative zero-variance")
  ctl$singularity_method<-"ridge"
  w<-optimal_weight(diag(c(1,0)),diag(2),ctl)
  expect_equal(w$ridge,1e-8)
  expect_gt(min(eigen(w$W,symmetric=TRUE)$values),0)
})

test_that("Hansen two-step copula bootstrap uses refit moments rather than integration noise", {
  a<-small_example(saturated=FALSE);a$Q<-a$target<-NULL;a$summaryX<-small_copula(700)
  expect_warning(fit<-do.call(CIMA,c(a,list(q_method="bootstrap",gmm_method="Hansen two-step",
    bootstrap_reps=12,bootstrap_mc_size=1800,seed=621))),"nearly singular moment covariance")
  expect_equal(fit$gmm$steps,2L)
  expect_match(fit$gmm$optimal$source,"refitted copula")
  expect_equal(fit$copula$bootstrap$successful,12L)
  expect_false(fit$copula$bootstrap$weight_refitted)
  expect_equal(vcov(fit),fit$variance$trial_covariance+fit$copula$bootstrap$theta_covariance,ignore_attr=TRUE)
  expect_equal(fit$variance$moment_covariance,fit$variance$trial_moment_covariance+
    fit$copula$bootstrap$moment_covariance,ignore_attr=TRUE)
})

test_that("reconstruction weights invert each trial's reconstructed effect covariance", {
  a <- two_trials("continuous")
  a$data_agd$mean1[1] <- a$data_agd$mean1[1] + .02
  pilot <- do.call(CIMA, a)
  fit <- do.call(CIMA, c(a, list(gmm_method = "reconstruction")))
  expect_equal(fit$gmm$method, "reconstruction")
  expect_equal(fit$gmm$weighting, "reconstruction")
  expect_equal(fit$gmm$steps, 2L)
  expect_null(fit$gmm$optimal)
  expect_equal(fit$gmm$initial_theta, coef(pilot))
  expect_equal(fit$gmm$initial_W, pilot$moments$W)
  W <- fit$moments$W; S <- fit$gmm$reconstruction$covariance
  for (s in c("s1", "s2")) {
    r <- which(fit$data$trial == s)
    sigma <- pilot$variance$trials[[s]]$Sigma[seq_along(r), seq_along(r)]
    # Same n_s scale and diagonal as the one-step weight; full within-trial covariance.
    expect_equal(unname(diag(sigma)), pilot$trial_info$n[match(s, pilot$trial_info$trial)] * fit$data$seTE[r]^2)
    expect_equal(unname(S[r, r]), unname(sigma))
    expect_equal(unname(W[r, r]), unname(solve(sigma)), tolerance = 1e-8)
    expect_gt(max(abs(sigma[upper.tri(sigma)])), 0)
  }
  expect_equal(W[1:5, 6:10], matrix(0, 5, 5), ignore_attr = TRUE)
  expect_equal(names(fit$gmm$reconstruction$condition), c("s1", "s2"))
  D <- fit$CATE$J_m_theta
  expect_equal(unname(coef(fit)), as.vector(solve(crossprod(D, W %*% D), crossprod(D, W %*% fit$data$TE))), tolerance = 1e-8)
  J <- -solve(crossprod(D, W %*% D), crossprod(D, W))
  expect_equal(vcov(fit), J %*% fit$variance$moment_covariance %*% t(J), ignore_attr = TRUE, tolerance = 1e-8)
  expect_match(fit$moments$weight_note, "Reconstruction weighting")
  expect_output(print(fit), "GMM weighting: reconstruction")
  point <- do.call(CIMA, c(a, list(gmm_method = "reconstruction", variance = FALSE)))
  expect_equal(coef(point), coef(fit), tolerance = 1e-10)
  expect_true(all(is.na(vcov(point))))
})

test_that("reconstruction weighting uses the effect block of a supplied Sigma", {
  a <- small_example(saturated = FALSE)
  base <- do.call(CIMA, a)
  sigma <- base$variance$trials$s1$Sigma
  sigma[1:5, 1:5] <- sigma[1:5, 1:5] + diag(c(.5, .2, .3, .1, .4))
  fit <- do.call(CIMA, c(a, list(gmm_method = "reconstruction", Sigma = list(s1 = sigma))))
  expect_equal(unname(fit$moments$W), unname(solve(sigma[1:5, 1:5])), tolerance = 1e-8)
  expect_equal(fit$variance$working_control$model, "supplied Sigma")
})

test_that("the four weighting options are labelled and a supplied W stays one-step", {
  a <- two_trials()
  expect_equal(do.call(CIMA, a)$gmm$weighting, "one-step")
  W <- diag(seq(1, 2, length.out = 10))
  user <- do.call(CIMA, c(a, list(W = W)))
  expect_equal(user$gmm$method, "one-step")
  expect_equal(user$gmm$weighting, "user-supplied W (one-step)")
  expect_equal(user$moments$W, W, ignore_attr = TRUE)
  expect_equal(user$gmm$steps, 1L)
  expect_output(print(user), "GMM weighting: user-supplied W \\(one-step\\)")
  # With a second-stage weighting, W replaces only the pilot weight.
  piloted <- do.call(CIMA, c(a, list(W = W, gmm_method = "reconstruction")))
  expect_equal(piloted$gmm$initial_W, W, ignore_attr = TRUE)
  expect_equal(piloted$gmm$initial_theta, coef(user))
  expect_equal(unname(piloted$moments$W), unname(piloted$gmm$reconstruction$W))
  expect_warning(hansen <- do.call(CIMA, c(a, list(gmm_method = "Hansen two-step"))), "nearly singular moment covariance")
  expect_equal(hansen$gmm$weighting, "Hansen two-step")
  expect_error(do.call(CIMA, c(a, list(gmm_method = "two-step"))), "now 'Hansen two-step'")
  expect_error(do.call(CIMA, c(a, list(gmm_method = "optimal"))), "should be one of")
})

test_that("reconstruction weighting rejects informative zero-variance reports", {
  a <- small_example(); a$data_agd$event1 <- a$data_agd$event2 <- 0L
  expect_error(do.call(CIMA, c(a, list(gmm_method = "reconstruction"))), "Reconstruction weighting needs a nonzero covariance")
  ctl <- list(rank_tol = 1e-9, singularity_method = "none", ridge_strength = 1e-8)
  expect_error(optimal_weight(diag(c(1, 0)), diag(2), ctl, "Reconstructed effect covariance for trial s1",
                              "Reconstruction weighting"), "trial s1 has informative zero-variance")
})

test_that("MVLP and copula bootstrap keep the reconstruction weight fixed", {
  a <- two_trials()
  fit <- do.call(CIMA, c(a, list(method = "MVLP", gmm_method = "reconstruction")))
  pilot <- do.call(CIMA, c(a, list(method = "MVLP")))
  for (s in c("s1", "s2")) {
    r <- which(fit$data$trial == s)
    sigma <- pilot$variance$trials[[s]]$Sigma[seq_along(r), seq_along(r)]
    expect_equal(unname(fit$moments$W[r, r]), unname(solve(sigma)), tolerance = 1e-8)
    D <- fit$CATE$J_m_theta[r, ]; W <- fit$moments$W[r, r]
    expect_equal(unname(coef(fit)[, s]), as.vector(solve(crossprod(D, W %*% D), crossprod(D, W %*% fit$data$TE[r]))), tolerance = 1e-8)
  }
  b <- small_example(saturated = FALSE); b$Q <- b$target <- NULL; b$summaryX <- small_copula(700)
  boot <- do.call(CIMA, c(b, list(q_method = "bootstrap", gmm_method = "reconstruction",
    bootstrap_reps = 8, bootstrap_mc_size = 1500, seed = 11)))
  expect_equal(boot$copula$bootstrap$successful, 8L)
  expect_match(boot$copula$bootstrap$note, "second-stage weight is held fixed")
  expect_equal(vcov(boot), boot$variance$trial_covariance + boot$copula$bootstrap$theta_covariance, ignore_attr = TRUE)
})

test_that("badly conditioned second-stage weights are cautioned", {
  a <- two_trials()
  # The binary fixture's reconstruction weights have scaled condition numbers near 4e4.
  rec <- expect_silent(do.call(CIMA, c(a, list(gmm_method = "reconstruction"))))
  k <- rec$gmm$reconstruction$weight_condition
  expect_equal(names(k), c("s1", "s2"))
  expect_true(all(k > 1e4 & k < 1e5))
  expect_length(rec$cautions, 0)
  expect_equal(rec$gmm$weight_condition_limit, 1e5)
  # weight_condition is the condition number of the scaled covariance that is inverted.
  for (s in names(k)) {
    e <- eigen(cov2cor(rec$gmm$reconstruction$by_trial[[s]]$covariance), symmetric = TRUE, only.values = TRUE)$values
    expect_equal(unname(k[s]), max(e) / min(e), tolerance = 1e-8)
  }
  # A lower limit cautions both trials by name and still returns the same fit.
  expect_warning(low <- do.call(CIMA, c(a, list(gmm_method = "reconstruction",
    control = list(weight_condition_limit = 1e4)))),
    "reconstruction weight inverts nearly singular effect covariances \\(scaled condition number above 1e\\+04: trial s1 .+, trial s2 ")
  expect_equal(coef(low), coef(rec))
  expect_length(low$cautions, 1)
  expect_output(print(low), "Caution:")
  # The Hansen weight for the same reports is worse conditioned; Inf disables the caution.
  expect_warning(hansen <- do.call(CIMA, c(a, list(gmm_method = "Hansen two-step"))),
                 "a nearly singular moment covariance \\(scaled condition number 6.6e\\+05, above 1e\\+05\\)")
  expect_equal(hansen$cautions, hansen$cautions[grepl("Hansen two-step weight", hansen$cautions)])
  quiet <- expect_silent(do.call(CIMA, c(a, list(gmm_method = "Hansen two-step",
    control = list(weight_condition_limit = Inf)))))
  expect_equal(coef(quiet), coef(hansen))
  expect_length(quiet$cautions, 0)
  # One-step fits invert no covariance.
  expect_silent(do.call(CIMA, c(a, list(control = list(weight_condition_limit = 1)))))
  expect_error(do.call(CIMA, c(a, list(control = list(weight_condition_limit = .5)))), "weight_condition_limit must be")
})

test_that("weight conditioning ignores exactly redundant directions and ridge weights", {
  ctl <- list(rank_tol = 1e-9, singularity_method = "none", ridge_strength = 1e-8)
  # The third report duplicates the first: its null direction gets zero weight.
  C <- matrix(c(1, 0, 1, 0, 4, 0, 1, 0, 1), 3)
  w <- optimal_weight(C, cbind(c(1, 0, 1), c(0, 1, 0)), ctl)
  expect_equal(w$rank, 2)
  expect_gt(w$condition, 1e12)
  expect_equal(w$weight_condition, 2)
  expect_length(weight_caution(w, "Hansen two-step", 1.5), 1)
  expect_length(weight_caution(w, "Hansen two-step", 2), 0)
  # A ridge weight is already reported as regularization and is not cautioned again.
  ctl$singularity_method <- "ridge"
  ridged <- optimal_weight(diag(c(1, 0)), diag(2), ctl)
  expect_gt(ridged$weight_condition, 1e7)
  expect_length(weight_caution(ridged, "Hansen two-step", 1e5), 0)
})
