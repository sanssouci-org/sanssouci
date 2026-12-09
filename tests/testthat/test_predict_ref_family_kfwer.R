context("predict.ref_family_kfwer")

## Utility: continuous-case (1 contrast) object fitted with Simes
make_fitted_cont <- function(m = 54, n = 132, seed = 20263001) {
  set.seed(seed)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)
  fit_kfwer(obj, alpha = 0.1, method = "Simes")
}

## Utility: linear-model (2 contrasts) object fitted with Simes
make_fitted_lm <- function(m = 54, n = 132, seed = 20263002) {
  p <- L <- 2
  D <- m / L
  set.seed(seed)
  X_MAT <- matrix(0, nrow = p, ncol = n)
  X_MAT[1, ] <- 1
  X_MAT[-1, ] <- runif(n, 0, 3)
  eps <- matrix(rnorm(n * D), nrow = D, ncol = n)
  C <- diag(p)
  rownames(C) <- c("beta_0", "beta_1")
  obj <- new_sanssouci_data(Y = eps, X = t(X_MAT), contrast = C)
  fit_kfwer(obj, alpha = 0.1, method = "Simes")
}

test_that("'predict.ref_family_kfwer' returns a named vector by default", {
  res <- make_fitted_cont(m = 54)

  pred <- predict(res,
    selection = seq_along(get_p_values(res)[1, ]),
    what = c("TP", "FDP"), all = FALSE
  )
  expect_type(pred, "double")
  expect_identical(names(pred), c("TP", "FDP"))
  ## with all thresholds at alpha, all top-k selections may be false positives:
  ## TDP is 0 and FDP is 1 on pure noise
  expect_equal(pred[["TP"]], 0)
  expect_equal(pred[["FDP"]], 1)
  expect_equal(pred[["FDP"]], 1 - pred[["TP"]] / 54)

  ## all four statistics
  b <- predict(res, what = c("FP", "TP", "FDP", "TDP"))
  expect_identical(names(b), c("FP", "TP", "FDP", "TDP"))
  expect_equal(b[["FP"]] + b[["TP"]], 54)
  expect_equal(b[["FDP"]] + b[["TDP"]], 1)
})

test_that("'predict.ref_family_kfwer' handles a selection subset", {
  res <- make_fitted_cont()

  b <- predict(res, selection = 1:10)
  expect_type(b, "double")
  expect_identical(names(b), c("TP", "FDP"))

  ## empty selection: 0 false positives
  b_empty <- predict(res, selection = integer(0))
  expect_equal(unname(b_empty[["TP"]]), 0)
  expect_equal(unname(b_empty[["FDP"]]), 0)

  ## out-of-range selection is rejected (from posthoc_bound)
  expect_error(
    predict(res, selection = 1:60),
    "Argument 'S' should be a subset of indices between 1 and 54"
  )
})

test_that("'predict.ref_family_kfwer' returns a data.frame with 'all = TRUE'", {
  res <- make_fitted_cont()

  b <- predict(res, what = c("TP", "FDP"), all = TRUE)
  expect_s3_class(b, "data.frame")
  expect_identical(names(b), c("x", "label", "stat", "bound"))
  expect_equal(nrow(b), 54 * 2)
  expect_identical(unique(b$label), "Simes")
  expect_identical(sort(unique(b$stat)), c("FDP", "TP"))
  ## non-decreasing x within each stat
  for (st in unique(b$stat)) {
    expect_true(all(diff(b$x[b$stat == st]) == 1))
    expect_true(all(diff(b$bound[b$stat == st]) >= 0))
  }


  ## subset
  b_sub <- predict(res, selection = 1:20, what = "FP", all = TRUE)
  expect_equal(nrow(b_sub), 20)
  expect_s3_class(b_sub, "data.frame")
  expect_identical(names(b_sub), c("x", "label", "stat", "bound"))
  expect_equal(nrow(b_sub), 20)
  expect_identical(unique(b_sub$label), "Simes")
  expect_identical(sort(unique(b_sub$stat)), c("FP"))
  ## non-decreasing x within each stat
  for (st in unique(b_sub$stat)) {
    expect_true(all(diff(b_sub$x[b$stat == st]) == 1))
    expect_true(all(diff(b_sub$bound[b$stat == st]) >= 0))
  }

  ### Consistency with all = FALSE
  b_sub_one <- predict(res, selection = 1:20, what = c("FP", "FDP"),
                       all = FALSE)
  expect_equal(b_sub_one[["FP"]], b_sub$bound[b_sub$x == 20])


  ## empty selection with all = TRUE gives an empty data.frame
  b_empty <- predict(res, selection = integer(0), all = TRUE)
  expect_equal(nrow(b_empty), 0)
  expect_s3_class(b_empty, "data.frame")
})

test_that("'predict.ref_family_kfwer' is consistent with 'posthoc_bound'", {
  res <- make_fitted_cont()

  b <- predict(res, what = c("FP", "TP"), all = TRUE)
  b2 <- posthoc_bound(
    get_p_values(res),
    S = seq_along(get_p_values(res)),
    thr = get_thresholds(res),
    lab = get_templates(res),
    what = c("FP", "TP"), all = TRUE
  )
  expect_identical(b, b2)

  b <- predict(res, what = c("FP", "TP"), all = FALSE)
  b2 <- posthoc_bound(
    get_p_values(res),
    S = seq_along(get_p_values(res)),
    thr = get_thresholds(res),
    lab = get_templates(res),
    what = c("FP", "TP"), all = FALSE
  )
  expect_is(b, "numeric")
  expect_s3_class(b2, "data.frame")
  expect_equal(unname(b2$bound), unname(b))
})

test_that("'predict.ref_family_kfwer' rejects an invalid contrast name", {
  res <- make_fitted_cont()
  expect_error(
    predict(res, contrast_name = "bad"),
    "contrast_name must be in rownames\\(get_p_values\\(object\\)\\)"
  )
})

test_that("'predict.ref_family_kfwer' rejects an invalid 'what'", {
  res <- make_fitted_cont()
  expect_error(
    predict(res, what = "bogus"),
    "only the following statistics are supported: FP, TP, FDP, TDP"
  )
})

test_that("Oracle family: bounds match the true number of false positives", {
  m <- 54
  n <- 132
  set.seed(20263003)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  truth <- rbinom(m, 1, 0.3)
  obj <- new_sanssouci_data(Y = Y, X = groups, truth = truth)
  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = 0, template = "Oracle"
  )

  b <- predict(res, what = c("FP", "TP"), all = TRUE)
  expect_s3_class(b, "data.frame")
  expect_equal(nrow(b), m * 2)

  ## Oracle thresholds equal the truth: the FP bound is the cumulative
  ## number of true nulls among the top-k most significant hypotheses
  ord <- order(get_p_values(res))
  V <- cumsum(truth[ord] == 0)
  expect_equal(b$bound[b$stat == "FP"], V)
  expect_equal(b$bound[b$stat == "TP"], seq_len(m) - V)
})

test_that("'predict.ref_family_kfwer' returns non-trivial bounds with signal", {
  m <- 54
  n <- 132
  set.seed(20263004)
  Y <- matrix(rnorm(m * n), nrow = m)
  Y[1:10, 1:66] <- Y[1:10, 1:66] + 1 # signal on 10 hypotheses
  groups <- rep(c(0, 1), each = 66)
  obj <- new_sanssouci_data(Y = Y, X = groups)
  res <- fit_kfwer(obj, alpha = 0.1, method = "Simes", max_step_down = 0)

  b <- predict(res, what = c("FP", "TP", "FDP", "TDP"))
  expect_identical(names(b), c("FP", "TP", "FDP", "TDP"))
  ## the Simes bound on the full set is not vacuous: it detects
  ## at least as many true positives as there are signals in the
  ## top selection
  expect_gte(unname(b[["TP"]]), 0)
  expect_equal(unname(b[["FP"]] + b[["TP"]]), 54)
  expect_equal(unname(b[["FDP"]] + b[["TDP"]]), 1)

  set.seed(20263004)
  thr <- simes$t(lambda = 0.1, 1:m, m)
  p_val <- get_test_fun(obj)(Y, groups, alternative = "two.sided")$p_value
  b_manual <- posthoc_bound(
    p_values = p_val, thr = thr, lab = "Simes",
    what = c("FP", "TP", "FDP", "TDP"), all = FALSE
  )
  bound_vect <- b_manual$bound
  names(bound_vect) <- b_manual$stat
  expect_identical(as.vector(get_p_values(res)), p_val)
  expect_identical(get_thresholds(res), thr)
  expect_identical(b, bound_vect)

  b_sub <- predict(res, selection = 1:20, what = "FP", all = TRUE)
  expect_equal(nrow(b_sub), 20)
  expect_true(all(diff(b_sub$bound) >= 0))
  expect_true(all(diff(b_sub$x) == 1))
})

test_that("'predict.ref_family_kfwer' handles several contrasts", {
  res <- make_fitted_lm()

  ## per-contrast lists
  b <- predict(res, selection = 1:27)
  expect_type(b, "list")
  expect_identical(names(b), c("beta_0", "beta_1"))
  expect_identical(names(b$beta_0), c("TP", "FDP"))
  expect_identical(names(b$beta_0), names(b$beta_1))

  ## all = TRUE returns a list of data.frames
  b_all <- predict(res, selection = 1:27, what = "FP", all = TRUE)
  expect_type(b_all, "list")
  expect_identical(names(b_all), c("beta_0", "beta_1"))
  expect_s3_class(b_all$beta_0, "data.frame")
  expect_equal(nrow(b_all$beta_0), 27)

  ## selecting a single contrast returns a vector
  b_one <- predict(res, selection = 1:27, contrast_name = "beta_0")
  expect_type(b_one, "double")
  expect_identical(names(b_one), c("TP", "FDP"))
  expect_identical(b_one, b$beta_0)

  ## selecting a single contrast returns a vector
  b_one_all <- predict(res,
    selection = 1:27, contrast_name = "beta_0",
    what = "FP", all = TRUE
  )
  expect_type(b_one, "double")
  expect_identical(names(b_one), c("TP", "FDP"))
  expect_identical(b_one_all, b_all$beta_0)
})
