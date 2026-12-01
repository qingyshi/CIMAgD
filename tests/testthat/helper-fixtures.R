small_example <- function(outcome = "binary", saturated = TRUE) {
  Q <- expand.grid(x = 0:1, z = 0:1)[rep(1:4, each = 50), ]
  grid <- expand.grid(x = 0:1, z = 0:1)
  prob <- c(.1, .2, .3, .4)
  rows <- data.frame(trial = "s1", subgroup = c("overall", "x", "x", "z", "z"),
    stratum = c("TRUE", "x == 0", "x == 1", "x == 0", "x == 1"))
  indicators <- cbind(1, grid$x == 0, grid$x == 1, grid$z == 0, grid$z == 1)
  pr <- colSums(indicators * prob)
  conditional <- sweep(indicators * prob, 2, pr, "/")
  theta <- if (outcome == "binary") c(.1, .05, -.02) else c(1, .5, -.2)
  g <- as.vector(cbind(1, grid$x, grid$z) %*% theta)
  c0 <- if (outcome == "binary") .3 + .03 * grid$x + .02 * grid$z else 2 + .3 * grid$x + .2 * grid$z
  nu0 <- colSums(conditional * c0); nu1 <- colSums(conditional * (c0 + g))
  rows$n1 <- rows$n2 <- as.integer(pr * 10000)
  if (outcome == "binary") {
    rows$event1 <- round(nu1 * rows$n1); rows$event2 <- round(nu0 * rows$n2)
  } else {
    rows$mean1 <- nu1; rows$mean2 <- nu0
    rows$se1 <- sqrt((2 + colSums(conditional * sweep(matrix(c0 + g, 4, 5), 2, nu1, "-")^2)) / rows$n1)
    rows$se2 <- sqrt((1 + colSums(conditional * sweep(matrix(c0, 4, 5), 2, nu0, "-")^2)) / rows$n2)
  }
  mu <- colSums(cbind(grid$x, grid$z, grid$x * grid$z) * prob)
  if (!saturated) mu <- mu[1:2]
  list(data_agd = rows, mu = list(s1 = mu), Q = Q, target = Q,
       formula_cate = ~ x + z, formula_tilting = if (saturated) ~ x * z else ~ x + z)
}

fit_small <- function(outcome = "binary", saturated = TRUE, ...) {
  do.call(CIMA, c(small_example(outcome, saturated), list(...)))
}

# Two trials sharing the small design; the second has different arm reports.
two_trials <- function(outcome = "binary") {
  a <- small_example(outcome, saturated = FALSE)
  b <- a$data_agd; b$trial <- "s2"
  if (outcome == "binary") {
    b$event1 <- pmin(b$n1, round(b$event1 * 1.15)); b$event2 <- round(b$event2 * .9)
  } else b$mean1 <- b$mean1 + c(.2, .1, .3, .25, .15)
  a$data_agd <- rbind(a$data_agd, b); a$mu$s2 <- a$mu$s1
  a
}

small_copula <- function(n = 600L) list(n = n,
  marginals = data.frame(variable = c("x", "z"), distribution = "bernoulli", mean = c(.45, .55)),
  correlation = matrix(c(1, .2, .2, 1), 2))

# One trial with no effect for z <= 0 and a risk difference of .7 for z > 0. The
# linear CATE in z then leaves [-1, 1] at the upper end of Q (z > 3.7).
extrapolating_example <- function() list(
  data_agd = data.frame(trial = "s1", subgroup = c("overall", "z", "z"),
    stratum = c("TRUE", "z <= 0", "z > 0"), n1 = c(2000, 1000, 1000), n2 = c(2000, 1000, 1000),
    event1 = c(1100, 200, 900), event2 = c(400, 200, 200)),
  mu = list(s1 = c(z = 0)), Q = data.frame(z = seq(-4, 4, length.out = 401)),
  formula_cate = ~ z, formula_tilting = ~ z)
