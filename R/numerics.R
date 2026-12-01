# Rank decisions use dimensionless coordinates; the public MP solution minimizes
# Euclidean coefficient norm in the original parameterization.
scaled_svd <- function(a, tol) {
  scale <- sqrt(colSums(a^2)); scale[scale == 0] <- 1
  normalized <- sweep(a, 2, scale, "/")
  z <- svd(normalized, nv = ncol(a))
  keep <- z$d > max(z$d, 0) * tol
  list(scale = scale, normalized = normalized, svd = z, keep = keep, rank = sum(keep))
}

mp_operator <- function(a, decomposition) {
  z <- decomposition$svd; keep <- decomposition$keep
  out <- matrix(0, ncol(a), nrow(a))
  if (any(keep)) out <- sweep(z$v[, which(keep), drop = FALSE] %*%
    (t(z$u[, keep, drop = FALSE]) / z$d[keep]), 1, decomposition$scale, "/")
  if (decomposition$rank < ncol(a)) {
    null <- sweep(z$v[, seq.int(decomposition$rank + 1L, ncol(a)), drop = FALSE],
                  1, decomposition$scale, "/")
    null <- qr.Q(qr(null, LAPACK = TRUE))
    out <- out - null %*% crossprod(null, out)
  }
  out
}

jacobian_report <- function(a, label, control, rank) {
  method <- control$singularity_method %||% "none"
  enabled <- control$jacobian_diagnostics %||% TRUE
  if (rank < ncol(a) && method == "none") {
    report <- diagnose_jacobian(a, control$rank_tol, control$condition_limit)
    report$rank <- rank; report$full_rank <- FALSE; report$status <- "singular"
    stop(structure(list(message = paste0(label, " is singular: rank ", rank, " of ", ncol(a),
      ". Remove redundant terms or choose an explicit singularity method."), call = NULL,
      matrix_name = label, diagnostics = report), class = c("cima_singularity", "error", "condition")))
  }
  if (!enabled) return(NULL)
  report <- diagnose_jacobian(a, control$rank_tol, control$condition_limit)
  if (report$status == "ill_conditioned") warning(label, " is ill-conditioned (scaled condition ",
    signif(report$condition, 4), ").", call. = FALSE)
  report
}

least_squares_operator <- function(a, label, control) {
  z <- scaled_svd(a, control$rank_tol)
  method <- control$singularity_method %||% "none"
  report <- jacobian_report(a, label, control, z$rank)
  used <- z$rank < ncol(a)
  lambda <- if (used && method == "ridge") control$ridge_strength else 0
  if (lambda > 0) {
    inverse <- solve(crossprod(z$normalized) + diag(lambda, ncol(a)), t(z$normalized))
    inverse <- sweep(inverse, 1, z$scale, "/")
  } else inverse <- mp_operator(a, z)
  list(inverse = inverse, diagnostics = report, rank = z$rank, method = method,
       used = used, ridge = lambda, scales = z$scale)
}

# A congruence-scaled ridge H + lambda*diag(diag(H)) is unchanged by
# changing units of h. Zero columns get unit scale and have no fitted effect.
symmetric_inverse <- function(a, label, control, report = TRUE) {
  scale <- sqrt(pmax(diag(a), 0)); scale[scale == 0] <- 1
  correlation <- symmetrize(a / outer(scale, scale))
  eig <- eigen(correlation, symmetric = TRUE)
  rank <- sum(eig$values > max(eig$values, 0) * control$rank_tol)
  method <- control$singularity_method %||% "none"
  if (rank < ncol(a) && method == "none")
    jacobian_report(correlation, label, control, rank)
  dg <- if (report) jacobian_report(correlation, label, control, rank) else NULL
  lambda <- if (rank < ncol(a) && method == "ridge") control$ridge_strength else 0
  if (lambda > 0) inverse <- solve(correlation + diag(lambda, ncol(a))) / outer(scale, scale)
  else if (rank == ncol(a)) inverse <- solve(correlation) / outer(scale, scale)
  else inverse <- mp_operator(a, scaled_svd(a, control$rank_tol))
  list(inverse = symmetrize(inverse), diagnostics = dg, rank = rank,
       method = method, used = rank < ncol(a), ridge = lambda, scales = scale)
}

# Inverse-covariance GMM weight on the covariance range, used by the Hansen
# two-step and reconstruction weightings. The condition number of the scaled
# covariance flags nearly dependent reports, whose inverse weights can be unstable.
# weight_condition is the condition number of the part actually inverted: exactly
# redundant directions get zero weight and do not count, nearly redundant ones do.
optimal_weight <- function(covariance, jacobian, control, label = "Moment sampling covariance",
                           purpose = "Hansen two-step GMM") {
  covariance <- validate_covariance(covariance, nrow(jacobian), label)
  sd <- sqrt(pmax(diag(covariance), 0)); sd[sd == 0] <- 1
  correlation <- symmetrize(covariance / outer(sd, sd))
  e <- eigen(correlation, symmetric = TRUE)
  keep <- e$values > max(e$values, 0) * control$rank_tol
  if (!any(keep)) stop(purpose, " needs a nonzero covariance (", label,
    "); use one-step GMM for deterministic moments.", call. = FALSE)
  lambda <- 0
  if (!all(keep)) {
    D <- sweep(jacobian, 1, sd, "/")
    columns <- sqrt(colSums(D^2)); columns[columns == 0] <- 1
    informative_null <- max(abs(crossprod(e$vectors[, !keep, drop = FALSE],
      sweep(D, 2, columns, "/")))) > sqrt(control$rank_tol)
    if (informative_null && control$singularity_method != "ridge")
      stop(label, " has informative zero-variance directions. Use one-step GMM or singularity_method='ridge'.", call. = FALSE)
    if (informative_null) lambda <- control$ridge_strength
  }
  inverse <- if (lambda > 0) solve(correlation + diag(lambda, nrow(correlation))) else
    tcrossprod(sweep(e$vectors[, keep, drop = FALSE], 2, sqrt(e$values[keep]), "/"))
  W <- symmetrize(inverse / outer(sd, sd))
  list(W = W, covariance = covariance, rank = sum(keep), ridge = lambda,
       condition = if (min(e$values) > 0) max(e$values) / min(e$values) else Inf,
       weight_condition = if (lambda > 0) (max(e$values) + lambda) / (max(min(e$values), 0) + lambda) else
         max(e$values[keep]) / min(e$values[keep]),
       method = if (lambda > 0) "scaled ridge" else if (all(keep)) "inverse" else "inverse on covariance range")
}

# Reconstruction weighting: invert every trial's full influence covariance of its
# reported effects, i.e., the effect block of its A.6.3 reconstruction (or of a
# supplied Sigma). It keeps the n_s scale and the diagonal n_s * seTE^2 of the
# one-step weight and adds the correlations between a trial's overlapping
# reports. Trials are independent, so the weight is block diagonal by trial.
reconstruction_weight <- function(variance, d, B, control) {
  J <- nrow(d)
  W <- covariance <- matrix(0, J, J, dimnames = list(d$row_id, d$row_id))
  parts <- list()
  for (s in unique(d$trial)) {
    r <- which(d$trial == s)
    sigma <- variance$trials[[s]]$Sigma[seq_along(r), seq_along(r), drop = FALSE]
    parts[[s]] <- optimal_weight(sigma, B[r, , drop = FALSE], control,
      paste0("Reconstructed effect covariance for trial ", s), "Reconstruction weighting")
    W[r, r] <- parts[[s]]$W; covariance[r, r] <- sigma
  }
  methods <- unique(vapply(parts, `[[`, character(1), "method"))
  list(W = W, covariance = covariance, rank = sum(vapply(parts, `[[`, numeric(1), "rank")),
       ridge = max(vapply(parts, `[[`, numeric(1), "ridge")),
       condition = vapply(parts, `[[`, numeric(1), "condition"),
       weight_condition = vapply(parts, `[[`, numeric(1), "weight_condition"),
       method = paste("trial-specific", paste(methods, collapse = "/"), "of the reconstructed effect covariance"),
       source = "effect block of each trial's reconstructed or supplied joint influence covariance",
       by_trial = parts)
}

# Hansen two-step weights per CATE block. For MVLP each trial's second-stage
# weight is the inverse of that trial's own moment covariance block, so every
# trial-specific CATE remains a separate GMM fit as in A.7.
optimal_weight_blocks <- function(covariance, B, blocks, control) {
  if (!is_trial_blocks(blocks)) return(optimal_weight(covariance, B, control))
  covariance <- validate_covariance(covariance, nrow(B), "Moment sampling covariance")
  W <- matrix(0, nrow(B), nrow(B))
  parts <- lapply(blocks, function(blk) {
    r <- blk$rows
    optimal_weight(covariance[r, r, drop = FALSE], B[r, , drop = FALSE], control,
                   paste0("Moment sampling covariance for trial ", blk$name))
  })
  for (k in seq_along(blocks)) W[blocks[[k]]$rows, blocks[[k]]$rows] <- parts[[k]]$W
  methods <- unique(vapply(parts, `[[`, character(1), "method"))
  list(W = W, covariance = covariance, rank = sum(vapply(parts, `[[`, numeric(1), "rank")),
       ridge = max(vapply(parts, `[[`, numeric(1), "ridge")),
       condition = vapply(parts, `[[`, numeric(1), "condition"),
       weight_condition = vapply(parts, `[[`, numeric(1), "weight_condition"),
       method = paste("trial-specific", paste(methods, collapse = "/")), by_trial = parts)
}

# Inverse-covariance weights amplify the least variable directions of the
# inverted covariance. Nearly redundant reports, such as an overall effect with
# exhaustive subgroup partitions, make these directions nearly singular; when
# the linear CATE does not fit all reports, the second-stage estimate can then
# move far from the one-step fit. Ridge-regularized blocks are already reported
# as regularized and are not repeated here.
weight_caution <- function(weight, method, limit) {
  parts <- weight$by_trial %||% list(weight)
  k <- vapply(parts, `[[`, numeric(1), "weight_condition")
  bad <- k > limit & vapply(parts, `[[`, numeric(1), "ridge") == 0
  if (!any(bad)) return(character())
  reconstruction <- method == "reconstruction"
  fmt <- function(x) formatC(x, digits = 2, format = "g")
  values <- if (is.null(weight$by_trial)) paste0("scaled condition number ", fmt(k), ", above ", fmt(limit)) else
    paste0("scaled condition number above ", fmt(limit), ": ", paste0("trial ", names(k)[bad], " ", fmt(k[bad]), collapse = ", "))
  paste0("The ", if (reconstruction) "reconstruction" else "Hansen two-step", " weight inverts ",
    if (sum(bad) > 1) "nearly singular " else "a nearly singular ",
    if (reconstruction) "effect covariance" else "moment covariance", if (sum(bad) > 1) "s" else "",
    " (", values, "). ",
    "Nearly redundant reports, such as an overall effect with exhaustive subgroup partitions, then get extreme weights, ",
    "so the estimate can move far from the one-step fit when the linear CATE does not fit all reports. ",
    "Compare it with the default one-step fit, or remove redundant reports.")
}

# A.7 minimum-variance linear pooling weights w = V^{-1}1 / (1'V^{-1}1).
minimum_variance_weights <- function(V, control, label) {
  M <- nrow(V)
  if (M == 1L) return(list(weights = 1, variance = V[1, 1], status = "single trial", regularized = FALSE))
  if (any(!is.finite(V))) stop("Pooling covariance for ", label, " is not finite.", call. = FALSE)
  V <- symmetrize(V)
  sd <- sqrt(pmax(diag(V), 0))
  scale <- ifelse(sd > 0, sd, 1)
  correlation <- V / outer(scale, scale)
  e <- eigen(correlation, symmetric = TRUE)
  rank <- if (all(sd > 0)) sum(e$values > max(e$values, 0) * control$rank_tol) else 0L
  if (rank == M) {
    x <- solve(V, rep(1, M))
    return(list(weights = x / sum(x), variance = 1 / sum(x), status = "positive definite", regularized = FALSE))
  }
  if ((control$singularity_method %||% "none") == "none")
    stop(structure(list(message = paste0("Covariance of the trial-specific transported estimates for ", label,
      " is singular, so minimum-variance pooling weights are not unique. Check zero-variance reports or ",
      "choose an explicit singularity method."), call = NULL, matrix_name = paste("Pooling covariance for", label),
      diagnostics = list(eigenvalues = e$values, sd = sd)), class = c("cima_singularity", "error", "condition")))
  ev <- eigen(V, symmetric = TRUE)
  keep <- ev$values > max(ev$values, 0) * control$rank_tol
  x <- if (any(keep)) as.vector(ev$vectors[, keep, drop = FALSE] %*%
    (crossprod(ev$vectors[, keep, drop = FALSE], rep(1, M)) / ev$values[keep])) else rep(0, M)
  weights <- if (abs(sum(x)) > sqrt(.Machine$double.eps) * max(1, sum(abs(x)))) x / sum(x) else rep(1 / M, M)
  list(weights = weights, variance = as.numeric(crossprod(weights, V %*% weights)),
       status = "singular covariance: Moore-Penrose weights", regularized = TRUE)
}
