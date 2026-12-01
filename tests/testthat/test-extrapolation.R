test_that("a binary CATE leaving [-1, 1] returns results with a caution", {
  a <- extrapolating_example()
  expect_warning(fit <- do.call(CIMA, a), "fitted binary CATE leaves \\[-1, 1\\].*3.49% of points")
  g <- as.vector(cbind(1, a$Q$z) %*% coef(fit))
  out <- abs(g) > 1
  expect_gt(max(g), 1)
  expect_equal(fit$diagnostics$cate_range$outside, mean(out))
  expect_equal(c(fit$diagnostics$cate_range$min, fit$diagnostics$cate_range$max), range(g))
  expect_length(fit$cautions, 1)
  expect_match(fit$cautions, "ATE, stay within \\[-1, 1\\] and remain valid")
  expect_match(fit$cautions, "truncated the working CATE to \\[-1, 1\\] at these points \\(s1\\)")
  expect_output(print(fit), "Caution:")
  # Ordinary inference is returned; the ATE averages the extrapolating CATE.
  expect_equal(fit$ATE$ATE, mean(g))
  expect_true(is.finite(fit$ATE$se) && fit$ATE$se > 0)
  expect_equal(fit$inference_status, "Paper's full-rank influence-function inference")
  # The working law truncates the CATE and keeps a positive-semidefinite covariance.
  ctl <- fit$variance$trials$s1$control
  expect_equal(ctl$gamma0[out], rep(0, sum(out))); expect_equal(ctl$gamma1[out], rep(1, sum(out)))
  expect_equal(ctl$gamma1[!out] - ctl$gamma0[!out], g[!out], tolerance = 1e-12)
  expect_equal(ctl$gamma0[!out], as.vector(cbind(1, a$Q$z[!out]) %*% ctl$beta), tolerance = 1e-12)
  expect_true(ctl$constrained)
  expect_equal(fit$variance$working_control$trial_specific_issues, "active risk bounds")
  expect_equal(fit$variance$working_control$cate_truncated, mean(out))
  expect_gte(min(eigen(fit$variance$trials$s1$Sigma, symmetric = TRUE)$values), -1e-10)
  # Point estimates do not use the reconstruction, which a point-only fit skips.
  expect_warning(point <- do.call(CIMA, c(a, list(variance = FALSE))), "leaves \\[-1, 1\\]")
  expect_equal(coef(point), coef(fit))
  expect_false(grepl("Covariance reconstruction", point$cautions))
  # Predictions are returned unchanged, with a warning when they extrapolate.
  expect_warning(p <- predict(fit, data.frame(z = c(0, 4))), "1 of 2 predictions")
  expect_equal(p, as.vector(cbind(1, c(0, 4)) %*% coef(fit)))
  expect_silent(predict(fit, data.frame(z = 0)))
})

test_that("a transported binary effect outside [-1, 1] receives its own caution", {
  a <- extrapolating_example(); a$target <- data.frame(z = c(3.8, 3.9, 4))
  w <- character()
  fit <- withCallingHandlers(do.call(CIMA, a), warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_equal(w, fit$cautions)
  expect_length(w, 2)
  expect_gt(fit$ATE$ATE, 1)
  expect_equal(fit$diagnostics$cate_range$sample, c("Q", "target"))
  expect_match(w[1], "target: 100% of points")
  expect_false(grepl("remain valid", w[1]))
  expect_match(w[2], "Transported binary effect outside \\[-1, 1\\]: overall = 1.03")
})

test_that("MVLP cautions name only the trials whose CATE leaves [-1, 1]", {
  a <- extrapolating_example()
  a$data_agd <- rbind(a$data_agd, transform(a$data_agd, trial = "s2", event1 = c(900, 300, 600)))
  a$mu$s2 <- a$mu$s1
  expect_warning(fit <- do.call(CIMA, c(a, list(method = "MVLP"))), "\\(trial s1, Q = target: 3.49% of points")
  expect_equal(fit$diagnostics$cate_range$cate, c("s1", "s2"))
  expect_equal(fit$diagnostics$cate_range$outside[2], 0)
  expect_false(grepl("trial s2", fit$cautions))
  wc <- fit$variance$working_control
  expect_gt(wc$cate_truncated[1], 0)
  expect_equal(wc$cate_truncated[2], 0)
  # Both candidate working means of trial s1 need active bounds; the tie keeps its own.
  expect_equal(wc$model, c("trial-specific", "trial-specific"))
  expect_equal(wc$common_issues[1], "active risk bounds")
  expect_equal(sum(fit$pooling$weights), 1)
  expect_true(all(is.finite(vcov(fit, "trial"))))
})

test_that("fits inside [-1, 1] and continuous outcomes have no caution", {
  binary <- expect_silent(fit_small())
  expect_length(binary$cautions, 0)
  expect_equal(binary$diagnostics$cate_range$outside, 0)
  continuous <- fit_small("continuous")
  expect_length(continuous$cautions, 0)
  expect_null(continuous$diagnostics$cate_range)
})
