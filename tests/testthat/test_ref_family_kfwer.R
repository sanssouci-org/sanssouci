context("ref_family_kfwer class")

## Utility: a small 'sanssouci_data' object in the continuous case
make_cont_obj <- function(m = 54, n = 132, seed = 20261130) {
  set.seed(seed)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  new_sanssouci_data(Y = Y, X = groups)
}

test_that("'new_ref_family_kfwer' builds a well-formed object", {
  pval <- matrix(runif(50), 5, 10)
  thr <- runif(10)
  obj <- new_ref_family_kfwer(
    alpha = 0.05, method = "Simes", adapt = FALSE, step_down = FALSE,
    n_permutations = NULL, K = 10, template = "Simes", p_cdfs = NULL,
    p_values = pval, thr = thr,
    hat_m0 = 10, lambda = 0.05
  )
  expect_s3_class(obj, "ref_family_kfwer")
  expect_identical(
    names(obj),
    c("parameters", "p_values", "thr", "hat_m0", "lambda")
  )

  expect_identical(obj$parameters$setting, "kFWER")
  expect_identical(obj$parameters$alpha, 0.05)
  expect_identical(obj$parameters$method, "Simes")
  expect_identical(obj$parameters$adapt, FALSE)
  expect_identical(obj$parameters$step_down, FALSE)
  expect_null(obj$parameters$n_permutations)
  expect_identical(obj$parameters$K, 10)
  expect_identical(obj$parameters$template, "Simes")
  expect_null(obj$parameters$p_cdfs)
  expect_identical(obj$p_values, pval)
  expect_identical(obj$thr, thr)
})

test_that("'get_*' methods round-trip on a 'ref_family_kfwer' object", {
  obj <- new_ref_family_kfwer(
    alpha = 0.05, method = "Simes", adapt = FALSE, step_down = FALSE,
    n_permutations = 10, K = 10, template = "Beta", p_cdfs = NULL,
    p_values = matrix(runif(50), 5, 10), thr = runif(10),
    hat_m0 = 10, lambda = 0.05
  )
  expect_identical(get_p_values(obj), obj$p_values)
  expect_identical(get_thresholds(obj), obj$thr)
  expect_identical(get_templates(obj), "Beta")
  expect_identical(get_n_permutations(obj), 10)
})

test_that("'fit_kfwer' returns a 'ref_family_kfwer' object with Simes", {
  obj <- make_cont_obj()
  res <- fit_kfwer(obj, alpha = 0.1, method = "Simes")
  expect_s3_class(res, "ref_family_kfwer")

  expect_identical(res$parameters$setting, "kFWER")
  expect_identical(res$parameters$alpha, 0.1)
  expect_identical(res$parameters$method, "Simes")
  expect_identical(res$parameters$template, "Simes")
  expect_identical(res$parameters$adapt, FALSE)
  expect_identical(res$parameters$step_down, FALSE)
  expect_equal(res$parameters$K, get_n_hyp(obj))
  expect_null(res$parameters$n_permutations)

  ## Simes thresholds: alpha * k / m
  m <- get_n_hyp(obj)
  expect_equal(res$thr, simes$t(0.1, 1:m, m))
  expect_equal(res$lambda, 0.1)
  expect_equal(res$hat_m0, m)
  expect_identical(get_p_values(res), get_p_values(obj))
  expect_length(res$thr, m)
})

test_that("'fit_kfwer' with Simes resets template and K", {
  obj <- make_cont_obj()
  expect_message(
    res <- fit_kfwer(obj,
                     alpha = 0.1, method = "Simes",
                     template = "Beta"
    ),
    "With method = 'Simes', template is set to 'Simes'"
  )
  expect_identical(res$parameters$template, "Simes")

  ## explicit K also resets
  expect_message(
    res <- fit_kfwer(obj, alpha = 0.1, method = "Simes", K = 10),
    "For the method = 'Simes', K is set to m"
  )
  expect_equal(res$parameters$K, get_n_hyp(obj))
})

test_that("'fit_kfwer' with Simes warns about unused n_permutations", {
  obj <- make_cont_obj()
  expect_warning(
    res <- fit_kfwer(obj, alpha = 0.1, method = "Simes", n_permutations = 100),
    "'n_permutations' is not used for method = 'Simes'"
  )
  expect_null(res$parameters$n_permutations)

  ## n_permutations = 0 does not warn
  res <- fit_kfwer(obj, alpha = 0.1, method = "Simes", n_permutations = 0)
  expect_s3_class(res, "ref_family_kfwer")
  expect_equal(res$parameters$n_permutations, 0)
})

test_that("'fit_kfwer' validates alpha", {
  obj <- make_cont_obj()
  expect_error(
    fit_kfwer(obj, alpha = -0.1, method = "Simes"),
    "Argument 'alpha' should be a numeric value in \\[0,1\\]"
  )
  expect_error(
    fit_kfwer(obj, alpha = 1.5, method = "Simes"),
    "Argument 'alpha' should be a numeric value in \\[0,1\\]"
  )
  expect_error(
    fit_kfwer(obj, alpha = "alpha", method = "Simes"),
    "Argument 'alpha' should be a numeric value in \\[0,1\\]"
  )
})

test_that("'fit_kfwer' rejects the 'Heterogeneous Simes' method", {
  obj <- make_cont_obj()
  expect_error(
    fit_kfwer(obj, alpha = 0.1, method = "Heterogeneous Simes"),
    "'Heterogeneous Simes' method not implemented yet"
  )
})

test_that("'fit_kfwer' messages when p_cdfs is given for other methods", {
  obj <- make_cont_obj()
  expect_message(
    res <- fit_kfwer(obj,
                     alpha = 0.1, method = "Simes",
                     p_cdfs = list(function(x) x)
    ),
    "'p_cdfs' only used for method 'Heterogeneous Simes'"
  )
  expect_null(res$parameters$p_cdfs)
})

test_that("'fit_kfwer' with 'lambda-calibration' and n_permutations = 0", {
  obj <- make_cont_obj()

  ## no message when n_permutations = 0
  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = 0, template = "Simes"
  )
  expect_s3_class(res, "ref_family_kfwer")
  expect_identical(res$parameters$method, "lambda-calibration")
  expect_identical(res$parameters$template, "Simes")
  expect_equal(res$parameters$K, get_n_hyp(obj))
  ## with K = m, Simes thresholds alpha * k / m
  m <- get_n_hyp(obj)
  expect_equal(res$thr, simes$t(0.1, (1:m), m))
  expect_equal(res$lambda, 0.1)
  expect_equal(res$hat_m0, m)
  res_naive_simes <- fit_kfwer(obj, alpha = 0.1, method = "Simes")
  expect_identical(get_thresholds(res), get_thresholds(res_naive_simes))

  ## Beta template with K == m warns
  expect_message(
    res <- fit_kfwer(
      obj,
      alpha = 0.1, method = "lambda-calibration",
      n_permutations = 0, template = "Beta"
    ),
    "For the template = 'Beta',  we recommend choosing K < m"
  )
})

test_that("'fit_kfwer' rejects the 'Notip' template", {
  obj <- make_cont_obj()
  expect_error(
    fit_kfwer(obj,
              alpha = 0.1, method = "lambda-calibration",
              template = "Notip"
    ),
    "'Notip' template is not currently implemented"
  )
})

test_that("'fit_kfwer' with 'lambda-calibration' and positive n_permutations", {
  m <- 54
  n <- 132
  obj <- make_cont_obj(m = m, n = n, seed = 20262002)
  n_permutations <- 5

  ## small number of permutations to keep the test fast
  set.seed(20262002)
  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = n_permutations, template = "Simes", K = 5
  )
  expect_s3_class(res, "ref_family_kfwer")
  expect_length(res$thr, 5)
  expect_gte(res$lambda, 0)
  expect_lte(res$lambda, 1)
  expect_identical(res$hat_m0, m)

  set.seed(20262002)
  null_groups <- replicate(n_permutations, sample(obj$groups))
  p0 <- get_test_fun(obj)(get_y(obj), null_groups, alternative = "two.sided")
  cal <- calibrate0(p0 = p0$p_value, m = m, alpha = 0.1, family = "Simes", K = 5)

  expect_identical(res$lambda, cal$lambda)
  expect_identical(res$thr, cal$thr)

  ## K = m keeps all thresholds
  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = 5, template = "Simes"
  )
  expect_length(res$thr, m)

  ## verbose variant emits progress output (plus the debug prints)
  out <- capture.output(
    res <- fit_kfwer(
      obj,
      alpha = 0.1, method = "lambda-calibration",
      n_permutations = 3, template = "Beta", K = 3, verbose = TRUE
    )
  )
  expect_s3_class(res, "ref_family_kfwer")
  expect_match(paste(out, collapse = " "), "Randomization p-values")
})

test_that("'fit_kfwer' with 'lambda-calibration' and the Oracle template", {
  m <- 54
  n <- 132
  set.seed(20262003)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  truth <- rbinom(m, 1, 0.3)
  obj <- new_sanssouci_data(Y = Y, X = groups, truth = truth)

  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = 0, template = "Oracle"
  )
  expect_s3_class(res, "ref_family_kfwer")
  expect_identical(res$thr, truth)
  expect_null(res$lambda)
  expect_identical(res$hat_m0, m)
})

test_that("'fit_kfwer' with the Oracle template requires truth", {
  obj <- make_cont_obj()
  expect_error(
    fit_kfwer(obj,
              alpha = 0.1, method = "lambda-calibration",
              template = "Oracle"
    ),
    "Please provide truth in new_sanssouci_data"
  )
})

test_that("'fit_kfwer' with 'lambda-calibration' requires a test function", {
  ## an object with no test function (p-values only)
  obj <- new_sanssouci_data(p_values = runif(30))
  expect_error(
    fit_kfwer(obj, alpha = 0.1, method = "lambda-calibration"),
    "Test function must be refered in new_sanssouci_data"
  )
})

test_that("'fit_kfwer' calibrates for each test type", {
  m <- 20
  n <- 40
  set.seed(20262004)
  Y <- matrix(rnorm(m * n), nrow = m)

  ## two-sample case (permutation)
  groups <- sample(c(0, 1), n, replace = TRUE)
  obj <- new_sanssouci_data(Y = Y, X = groups)
  set.seed(20262002)
  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = 5, template = "Simes", K = 5
  )
  expect_s3_class(res, "ref_family_kfwer")
  expect_length(res$thr, 5)
  set.seed(20262002)
  null_groups <- replicate(5, sample(groups))
  p0 <- get_test_fun(obj)(get_y(obj), null_groups, alternative = "two.sided")
  cal <- calibrate0(p0 = p0$p_value, m = m, alpha = 0.1, family = "Simes", K = 5)
  expect_identical(res$lambda, cal$lambda)
  expect_identical(res$thr, cal$thr)

  ## one-sample case (sign flipping)
  obj <- suppressMessages(new_sanssouci_data(Y = Y))
  set.seed(20262002)
  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = 5, template = "Simes", K = 5
  )
  expect_s3_class(res, "ref_family_kfwer")
  expect_length(res$thr, 5)
  set.seed(20262002)
  null_groups <- replicate(
    5,
    rbinom(n, 1, 0.5) * 2 - 1
  )
  p0 <- get_test_fun(obj)(get_y(obj), null_groups, alternative = "two.sided")
  cal <- calibrate0(p0 = p0$p_value, m = m, alpha = 0.1, family = "Simes", K = 5)
  expect_identical(res$lambda, cal$lambda)
  expect_identical(res$thr, cal$thr)

  ## continuous case
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)
  set.seed(20262002)
  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = 5, template = "Simes", K = 5
  )
  expect_s3_class(res, "ref_family_kfwer")
  expect_length(res$thr, 5)
  set.seed(20262002)
  null_groups <- replicate(5, sample(groups))
  p0 <- get_test_fun(obj)(get_y(obj), null_groups, alternative = "two.sided")
  cal <- calibrate0(p0 = p0$p_value, m = m, alpha = 0.1, family = "Simes", K = 5)
  expect_identical(res$lambda, cal$lambda)
  expect_identical(res$thr, cal$thr)

  ## linear model case
  p <- 2
  D <- m / p
  Xm <- matrix(0, nrow = p, ncol = n)
  Xm[1, ] <- 1
  Xm[-1, ] <- runif(n, 0, 3)
  eps <- matrix(rnorm(n * D), nrow = D, ncol = n)
  obj <- new_sanssouci_data(Y = eps, X = t(Xm), contrast = diag(p))

  set.seed(20262002)
  res <- fit_kfwer(
    obj,
    alpha = 0.1, method = "lambda-calibration",
    n_permutations = 5, template = "Simes", K = 5
  )
  expect_s3_class(res, "ref_family_kfwer")
  expect_length(res$thr, 5)
  set.seed(20262002)
  null_groups <- replicate(
    5,
    sample(1:n, n, replace = TRUE)
  )
  p0 <- get_test_fun(obj)(get_y(obj),
                          groups = null_groups,
                          alternative = "two.sided")
  cal <- calibrate0(p0 = p0$p_value, m = m, alpha = 0.1, family = "Simes", K = 5)
  expect_identical(res$lambda, cal$lambda)
  expect_identical(res$thr, cal$thr)
})

test_that("fit_kfwer' return error with wrong parameters", {
  ssd_obj <- make_cont_obj()
  expect_error(fit_kfwer(ssd_obj))
  expect_error(fit_kfwer(ssd_obj, alpha = 0.1, method = "tartampion"))
  expect_error(fit_kfwer(ssd_obj, alpha = 0.1, template = "tartampion"))
  expect_error(fit_kfwer(ssd_obj, alpha = 0.1, adapt = "tartampion"))
  expect_error(fit_kfwer(ssd_obj, alpha = 0.1, step_down = "tartampion"))
  expect_error(
    fit_kfwer(ssd_obj,
              alpha = 0.1, method = "lambda-calibration",
              n_permutations = "tartampion"
    ),
    "n_permutations must be a positive integer"
  )
  expect_error(
    fit_kfwer(ssd_obj,
              alpha = 0.1, method = "lambda-calibration",
              n_permutations = -1
    ),
    "n_permutations must be a positive integer"
  )
  expect_error(fit_kfwer(ssd_obj,
                         alpha = 0.1, method = "lambda-calibration",
                         K = "tartampion", n_permutations = 2
  ))
  expect_error(fit_kfwer(ssd_obj,
                         alpha = 0.1, method = "lambda-calibration",
                         n_permutations = 10,
                         K = -1
  ))
  expect_message(res <- fit_kfwer(ssd_obj,
                                  alpha = 0.1,
                                  method = "lambda-calibration",
                                  n_permutations = 10,
                                  K = get_n_hyp(ssd_obj) + 10
  ))
})

test_that("'volcano_plot.ref_family_kfwer' produces a ggplot", {
  m <- 54
  n <- 132
  set.seed(20262005)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)
  res <- fit_kfwer(obj, alpha = 0.1, method = "Simes")

  vp <- volcano_plot(x = obj, ref_family_kfwer_obj = res)
  expect_s3_class(vp, "ggplot")
})


####### test volcano_plot.ref_family_kfwer #######

test_that("'volcano_plot.ref_family_kfwer' rejects invalid contrasts", {
  obj <- make_cont_obj()
  res <- fit_kfwer(obj, alpha = 0.1, method = "Simes")

  expect_error(
    volcano_plot(x = obj, ref_family_kfwer_obj = res, contrast_name = "bad"),
    "Choose a contrast in Correlation test"
  )
})

test_that("'volcano_plot.ref_family_kfwer' rejects one-sample tests", {
  m <- 54
  n <- 132
  set.seed(20262006)
  Y <- matrix(rnorm(m * n), nrow = m)
  obj <- suppressMessages(new_sanssouci_data(Y = Y))
  res <- fit_kfwer(obj, alpha = 0.1, method = "Simes")

  expect_error(
    volcano_plot(x = obj, ref_family_kfwer_obj = res),
    "Can't do a volcano plot for one-sample tests!"
  )
})

test_that("'volcano_plot.sanssouci_data' rejects ref_family_kfwer", {
  m <- 54
  n <- 132
  set.seed(20262006)
  Y <- matrix(rnorm(m * n), nrow = m)
  obj <- new_sanssouci_data(Y = Y,
                            X = sample(c(0, 1), n, replace = TRUE))

  expect_error(
    volcano_plot(x = obj, ref_family_kfwer_obj = "a"),
    "'ref_family_kfwer_obj' must be a 'ref_family_kfwer' object."
  )
})

test_that("'volcano_plot.ref_family_kfwer' works on a two samples contrast", {
  m <- 54
  n <- 132
  set.seed(20262006)
  Y <- matrix(rnorm(m * n), nrow = m)
  obj <- new_sanssouci_data(Y = Y, X = sample(c(0, 1), n, replace = TRUE))
  res <- fit_kfwer(obj, alpha = 0.1, method = "Simes")

  vp <- volcano_plot(x = obj, ref_family_kfwer_obj = res)
  expect_s3_class(vp, "ggplot")
})


test_that("'volcano_plot.ref_family_kfwer' works on a linear model contrast", {
  m <- 54
  p <- 2
  n <- 132
  D <- m / p
  set.seed(20262007)
  Xm <- matrix(0, nrow = p, ncol = n)
  Xm[1, ] <- 1
  Xm[-1, ] <- runif(n, 0, 3)
  eps <- matrix(rnorm(n * D), nrow = D, ncol = n)
  C <- diag(p)
  rownames(C) <- c("beta_0", "beta_1")
  obj <- new_sanssouci_data(Y = eps, X = t(Xm), contrast = C)
  res <- fit_kfwer(obj, alpha = 0.1, method = "Simes")

  vp <- volcano_plot(x = obj, ref_family_kfwer_obj = res,
                     contrast_name = "beta_0")
  expect_s3_class(vp, "ggplot")
})
