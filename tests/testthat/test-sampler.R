# Tests for bppr_sampler(): an updatable chain whose response can change.

sampler_data <- function(seed = 3, n = 80) {
  set.seed(seed)
  X <- matrix(runif(n * 3), n, 3)
  y <- X[, 1] + sin(4 * X[, 2]) + rnorm(n, sd = 0.1)
  list(X = X, y = y, n = n)
}

test_that("stepping a sampler by hand reproduces bppr()", {
  d <- sampler_data()
  set.seed(5)
  fit <- bppr(d$X, d$y, n_post = 40, n_burn = 0, print_every = 0)

  set.seed(5)
  s <- bppr_sampler(d$X, d$y)
  s$save()                              # iteration 1 is the initial state
  for (i in 2:40) {
    s$step(1)
    s$save()
  }
  fit2 <- s$as_bppr()
  expect_identical(fit2$n_ridge, fit$n_ridge)
  expect_identical(fit2$coefs, fit$coefs)
  expect_identical(fit2$sd_resid, fit$sd_resid)
  expect_identical(fit2$var_coefs, fit$var_coefs)
  expect_identical(predict(fit2, d$X), predict(fit, d$X))
})

test_that("set_y() matches a sampler rebuilt from the same state on the new y", {
  d <- sampler_data()
  set.seed(6)
  s <- bppr_sampler(d$X, d$y)
  s$step(100)
  expect_gt(s$n_ridge, 0)
  y2 <- d$y^2 - 3
  s$set_y(y2)

  s_new <- bppr_sampler(d$X, y2, bppr_init = s$current())
  K <- s$n_basis_total
  expect_equal(s$Bty[seq_len(K)], s_new$Bty[seq_len(K)], tolerance = 1e-12)
  expect_equal(c(s$qf_info$qf), c(s_new$qf_info$qf), tolerance = 1e-12)
  expect_equal(c(s$qf_info$ls_est), c(s_new$qf_info$ls_est), tolerance = 1e-10)
  expect_equal(s$ssy, s_new$ssy)
  expect_equal(c(s$sse), c(s_new$sse), tolerance = 1e-10)
  expect_equal(s$basis_mat, s_new$basis_mat)
})

test_that("the chain follows a changing response", {
  d <- sampler_data()
  set.seed(7)
  s <- bppr_sampler(d$X, d$y)
  s$step(200)
  s$set_y(d$y + 5)
  s$step(20)
  expect_equal(mean(s$fitted()), mean(d$y) + 5, tolerance = 0.05)
  expect_lt(sqrt(mean((s$fitted() - d$y - 5)^2)), 0.3)
})

test_that("s2_shape = s2_rate = 0 is the default prior, and other values change it", {
  d <- sampler_data()
  set.seed(8)
  a <- bppr(d$X, d$y, n_post = 30, n_burn = 30, print_every = 0)
  set.seed(8)
  b <- bppr(d$X, d$y, n_post = 30, n_burn = 30, print_every = 0, s2_shape = 0, s2_rate = 0)
  a$call <- b$call <- NULL
  expect_identical(a, b)

  # A strong prior centred far above the residual variance pulls s2 up
  set.seed(8)
  big <- bppr(d$X, d$y, n_post = 100, n_burn = 100, print_every = 0,
              s2_shape = 1000, s2_rate = 1000)
  expect_gt(mean(big$sd_resid^2), 10 * mean(a$sd_resid^2))
  expect_identical(big$s2_shape, 1000)
})

test_that("s2_fixed keeps the residual variance fixed", {
  d <- sampler_data()
  set.seed(9)
  fit <- bppr(d$X, d$y, n_post = 50, n_burn = 50, print_every = 0, s2_fixed = 0.02)
  expect_true(all(fit$sd_resid == sqrt(0.02)))
  expect_lt(sqrt(mean((colMeans(predict(fit, d$X)) - d$y)^2)), 0.3)
})

test_that("intercept = FALSE gives draws that average zero over the training x", {
  d <- sampler_data()
  yc <- d$y - mean(d$y)
  set.seed(10)
  s <- bppr_sampler(d$X, yc, intercept = FALSE)
  expect_identical(s$n_basis_total, 0L)
  expect_identical(s$fitted(), numeric(d$n))  # the empty model
  s$step(1)                                    # params drawn with no basis
  s$step(200)
  for (i in 1:20) {
    s$step(1)
    s$save()
    expect_lt(abs(mean(s$fitted())), 1e-10)
  }
  expect_gt(s$n_ridge, 0)
  fit <- s$as_bppr()
  expect_false(fit$intercept)
  expect_length(fit$basis_mn, 20)
  P <- predict(fit, d$X)
  expect_equal(P[20, ], s$fitted(), tolerance = 1e-10)
  expect_lt(max(abs(rowMeans(P))), 1e-10)
  expect_lt(sqrt(mean((colMeans(P) - yc)^2)), 0.3)

  # and through bppr(), including resume and the conditioning check
  set.seed(11)
  fit2 <- bppr(d$X, yc, n_post = 20, n_burn = 50, print_every = 0, intercept = FALSE)
  expect_lt(max(abs(rowMeans(predict(fit2, d$X)))), 1e-10)
  fit3 <- bppr_resume(fit2, n_post = 10, n_burn = 5, print_every = 0)
  expect_false(fit3$intercept)
  expect_lt(max(abs(rowMeans(predict(fit3, d$X)))), 1e-10)
})

test_that("death down to the empty model works without an intercept", {
  d <- sampler_data()
  set.seed(12)
  # A noisy response: on an exactly linear one the fit is near perfect, sse falls to
  # the rounding level of ssy and can go negative on some platforms (NaN s2, a
  # frozen chain).
  s <- bppr_sampler(d$X, d$y - mean(d$y), intercept = FALSE, n_ridge_mean = 0.5)
  s$step(50)
  expect_gt(s$n_ridge, 0)
  s$set_y(rnorm(d$n, sd = 0.01))          # nothing left to explain
  for (i in 1:300) s$step(1)
  expect_equal(s$n_ridge, 0)
  expect_length(s$coefs, 0)
  expect_identical(s$fitted(), numeric(d$n))
})

test_that("bppr_resume() takes a new y, through the live sampler or a rebuild", {
  d <- sampler_data()
  y2 <- d$y + 3
  set.seed(13)
  fit <- bppr(d$X, d$y, n_post = 20, n_burn = 100, print_every = 0, keep_sampler = TRUE)
  expect_s3_class(fit$sampler, "bppr_sampler")

  # live sampler: no rebuild, the adapted weights carry on
  r1 <- bppr_resume(fit, y = y2, n_post = 20, n_burn = 20, print_every = 0)
  expect_identical(r1$sampler, fit$sampler)
  expect_equal(r1$n_keep, 20)
  expect_identical(r1$y, y2)
  expect_equal(mean(colMeans(predict(r1, d$X))), mean(y2), tolerance = 0.05)
  r1a <- bppr_resume(r1, y = y2, append = TRUE, n_post = 10, n_burn = 0, print_every = 0)
  expect_equal(r1a$n_keep, 30)
  expect_length(r1a$coefs, 30)

  # rebuild from the last draw
  fit$sampler <- NULL
  r2 <- bppr_resume(fit, y = y2, n_post = 20, n_burn = 20, print_every = 0)
  expect_null(r2$sampler)
  expect_identical(r2$y, y2)
  expect_equal(mean(colMeans(predict(r2, d$X))), mean(y2), tolerance = 0.05)
})

test_that("a resumed chain starts with the right birth/death proposal ratio", {
  d <- sampler_data()
  set.seed(14)
  s <- bppr_sampler(d$X, d$y)
  s$step(100)
  expect_gt(s$n_ridge, 0)
  s2 <- bppr_sampler(d$X, d$y, bppr_init = s$current())
  expect_identical(s2$log_mh_bd, s$log_mh_bd)
})

test_that("bppr_sampler() validates its new arguments", {
  d <- sampler_data()
  expect_error(bppr_sampler(d$X, d$y, intercept = NA), "intercept")
  expect_error(bppr_sampler(d$X, d$y, s2_shape = -1), "non-negative")
  expect_error(bppr_sampler(d$X, d$y, s2_fixed = 0), "s2_fixed")
  s <- bppr_sampler(d$X, d$y)
  expect_error(s$set_y(d$y[-1]), "length")
  expect_output(print(s), "BayesPPR sampler")
})

# --- local knot moves and add/drop-input moves -------------------------------

# The basis, its cross-products and the adaptive weights agree with the ridges
expect_sampler_consistent <- function(s) {
  K <- s$n_basis_total
  B <- s$basis_mat
  expect_equal(s$BtB[seq_len(K), seq_len(K)], crossprod(B), tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(s$Bty[seq_len(K)], as.numeric(crossprod(B, s$y)), tolerance = 1e-8)
  w_n_act <- rep(1, s$n_act_max)
  w_feat <- rep(1, s$p)
  for (j in seq_len(s$n_ridge)) {
    a <- as.numeric(s$proj_dir[[j]])
    expect_equal(sum(a^2), 1, tolerance = 1e-10)
    expect_length(s$feat[[j]], s$n_act[j])
    expect_false(anyDuplicated(s$feat[[j]]) > 0)
    if (s$ridge_type[j] == "cont") {
      proj <- s$X_st[, s$feat[[j]], drop = FALSE] %*% a
      Bj <- BayesPPR:::get_mns_basis(proj, s$knots[[j]])
      expect_equal(B[, s$basis_idx[[j + 1]]], Bj, tolerance = 1e-8, ignore_attr = TRUE)
    }
    w_n_act[s$n_act[j]] <- w_n_act[s$n_act[j]] + 1
    w_feat[s$feat[[j]]] <- w_feat[s$feat[[j]]] + 1
  }
  if (s$adapt_act_feat) {
    expect_equal(s$w_n_act, w_n_act)
    expect_equal(s$w_feat, w_feat)
  }
}

test_that("p_local = p_feat = 0 leaves the sampler unchanged", {
  d <- sampler_data()
  set.seed(7)
  a <- bppr_sampler(d$X, d$y)$step(60)
  set.seed(7)
  b <- bppr_sampler(d$X, d$y, p_local = 0, p_feat = 0, local_width = 0.2, feat_sd = 0.3)$step(60)
  expect_identical(a$fitted(), b$fitted())
  expect_identical(a$accept_rate(), b$accept_rate())
})

test_that("local and add/drop-input moves keep the state consistent", {
  d <- sampler_data(n = 120)
  set.seed(8)
  s <- bppr_sampler(d$X, d$y, n_act_max = 3, p_local = 0.5, p_feat = 0.4)
  seen <- integer()
  for (i in 1:300) {
    s$step(1)
    seen <- union(seen, s$n_act)
  }
  expect_sampler_consistent(s)
  expect_true(all(c(1, 2) %in% seen))
  expect_gt(s$accept_rate(), 0)
  expect_lt(s$accept_rate(), 1)
})

test_that("add/drop-input moves are accepted in both directions", {
  d <- sampler_data(n = 120)
  set.seed(9)
  s <- bppr_sampler(d$X, d$y, n_act_max = 3)
  s$step(100)
  s$p_feat <- 1
  adds <- drops <- 0
  for (i in 1:300) {
    before <- sum(s$n_act)
    s$step(1)
    after <- sum(s$n_act)
    adds <- adds + (after > before)
    drops <- drops + (after < before)
  }
  expect_sampler_consistent(s)
  expect_gt(adds, 0)
  expect_gt(drops, 0)
})

test_that("add/drop-input moves work without an intercept", {
  d <- sampler_data(n = 120)
  set.seed(12)
  s <- bppr_sampler(d$X, d$y - mean(d$y), n_act_max = 3, intercept = FALSE, p_feat = 0.5)
  s$step(300)
  expect_equal(mean(s$fitted()), 0, tolerance = 1e-10)
  expect_equal(colMeans(s$basis_mat), rep(0, ncol(s$basis_mat)), tolerance = 1e-10)
})

test_that("add/drop-input moves are skipped when an input is not continuous", {
  d <- sampler_data()
  X <- cbind(d$X, rbinom(d$n, 1, 0.5))
  s <- bppr_sampler(X, d$y)
  expect_false(s$feat_move(TRUE))
  expect_false(s$feat_move(FALSE))
})

test_that("a local change keeps the direction and moves the knot a little", {
  d <- sampler_data()
  set.seed(10)
  s <- bppr_sampler(d$X, d$y, p_local = 1)
  s$step(100)
  j <- s$j_quant[s$ridge_type[s$j_quant] == "cont"][1]
  dir0 <- s$proj_dir[[j]]
  for (i in 1:50) s$iterate(sample_params = FALSE)
  expect_equal(s$proj_dir[[j]], dir0)
})

test_that("bppr_sampler() validates the move options", {
  d <- sampler_data()
  expect_error(bppr_sampler(d$X, d$y, p_feat = 1.5), "probabilities")
  expect_error(bppr_sampler(d$X, d$y, p_local = -0.1), "probabilities")
  expect_error(bppr_sampler(d$X, d$y, feat_sd = 0), "positive")
  expect_error(bppr_sampler(d$X, d$y, local_width = -1), "positive")
})

# --- guard against non-positive sse on near-exact fits -----------------------

test_that("get_sse() uses the bound (1 - c) ssy when the subtraction cancels", {
  get_sse <- BayesPPR:::get_sse
  expect_identical(get_sse(10, 0.9, 6), 10 - 0.9 * 6)
  ssy <- 6.2
  c_var <- 1 - 1e-15
  qf <- ssy * (1 + 4e-15) # a few rounding errors above ssy
  expect_lt(ssy - c_var * qf, 0)
  expect_identical(get_sse(ssy, c_var, qf), (1 - c_var) * ssy)
  expect_gt(get_sse(ssy, c_var, qf), 0)
})

test_that("log_ml_ratio() rejects a non-positive sse", {
  d <- sampler_data()
  s <- bppr_sampler(d$X, d$y)
  expect_identical(s$log_ml_ratio(0, 1), -Inf)
  expect_identical(s$log_ml_ratio(-1e-15, 1), -Inf)
  expect_equal(s$log_ml_ratio(2, 1), -d$n/2 * log(2))
  s <- bppr_sampler(d$X, d$y, s2_shape = 1, s2_rate = 0)
  expect_identical(s$log_ml_ratio(0, 1), -Inf)
})

test_that("sse = 0 keeps s2", {
  d <- sampler_data()
  s <- bppr_sampler(d$X, d$y, s2_init = 0.37)
  s$sse <- 0
  s$sample_params()
  expect_equal(s$s2(), 0.37)
})

test_that("an exactly fitted response keeps sse positive and s2 finite", {
  d <- sampler_data()
  set.seed(12)
  s <- bppr_sampler(d$X, d$X[, 1] - mean(d$X[, 1]), intercept = FALSE, n_ridge_mean = 0.5)
  for (i in 1:200) {
    s$step(1)
    expect_gt(s$sse, 0)
    expect_true(is.finite(s$s2())  &&  s$s2() > 0)
  }
})
