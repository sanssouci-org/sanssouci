context("sanssouci_data class")

test_sanssouci_data_class <- function(obj,
                                      Y, groups_to_permute,
                                      X, m = nrow(Y), n = ncol(Y),
                                      type, contrast_name,
                                      test_fun_name, test_fun,
                                      test_fc = FALSE, C = NULL
){
  expect_s3_class(obj, "sanssouci_data")

  expected_names <- c(
    "Y", "X", "p_values", "estimates", "groups", "C", "contrast_name",
    "struct", "n_dimensions", "n_contrasts", "n_hypotheses", "n_obs",
    "n_variables", "test_fun", "test_fun_name", "type", "truth"
  )
  expect_identical(names(obj), expected_names)

  expect_identical(get_y(obj), Y)
  expect_identical(get_groups_to_permute(obj), groups_to_permute)
  expect_identical(obj$X, X)
  expect_equal(get_n_hyp(obj), m)
  expect_equal(get_n_obs(obj), n)
  expect_equal(get_test_type(obj), type)
  expect_identical(obj$contrast_name, contrast_name)
  expect_identical(obj$test_fun_name, test_fun_name)
  if(test_fun_name != "row_lm_test"){
    expect_identical(get_test_fun(obj), test_fun)
  }

  ## p-values and estimates are 1 x m matrices
  ## with the contrast name as row name
  p_values <- get_p_values(obj)
  expect_equal(dim(p_values), c(obj$n_contrasts, obj$n_dimensions))
  expect_identical(rownames(p_values), contrast_name)
  if(test_fc){
    estimates <- get_fold_changes(obj)
    expect_equal(dim(estimates), c(obj$n_contrasts, obj$n_dimensions))
    expect_identical(rownames(estimates), contrast_name)
  }

  ## the stored p-values coincide with a direct computation
  if(test_fun_name == "row_lm_test"){
    direct <- test_fun(Y, groups = groups_to_permute, X = X, C = C,
                       alternative = "two.sided")$p_value
  }else {
    direct <- test_fun(Y, X, alternative = "two.sided")$p_value
  }
  expect_equal(unname(as.vector(p_values)), unname(as.vector(direct)))
  expect_equal(obj$test_fun_name, test_fun_name)
}

test_that("Constructor rejects calls with no input", {
  expect_error(
    new_sanssouci_data(),
    "At least one of 'Y', 'p_values', 'X', 'contrast', 'struct' should be provided"
  )

  expect_error(new_sanssouci_data(X = 1),
               "'p_values' should be provided if 'Y' is NULL")
  expect_message(new_sanssouci_data(p_values = runif(10), X = 1),
                 paste("If 'Y' is not provided, 'X', 'contrast' and 'test_fun'",
                       "cannot be used")
  )
})

test_that("Only p_values are provided in new_sanssouc_data", {
  p_val <- runif(1:10)
  obj <- new_sanssouci_data(p_values = p_val)
  expect_null(obj$Y)
  expect_null(obj$X)
  expect_null(obj$estimates)
  expect_null(obj$groups)
  expect_null(obj$C)
  expect_null(obj$contrast_name)
  expect_null(obj$struct)
  expect_null(obj$n_obs)
  expect_null(obj$n_variables)
  expect_null(obj$test_fun)
  expect_null(obj$test_fun_name)
  expect_null(obj$type)
  expect_null(obj$truth)

  expect_equal(obj$n_dimensions, 10)
  expect_equal(obj$n_contrasts, 1)
  expect_equal(obj$n_hypotheses, 10)
  expect_identical(obj$p_values, p_val)
})

test_that("Constructor validates 'alternative'", {
  m <- 54
  n <- 132
  set.seed(20260601)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)

  ## the 'match.arg' error message is locale-dependent, only check the error
  expect_error(new_sanssouci_data(Y = Y, X = groups, alternative = "foo"))

  ## valid alternatives are accepted
  for (alt in c("two.sided", "less", "greater")) {
    obj <- new_sanssouci_data(Y = Y, X = groups, alternative = alt)
    expect_s3_class(obj, "sanssouci_data")
  }
})

test_that("Correctness of the constructor in the continuous case", {
  m <- 54
  n <- 132
  set.seed(20261130)
  Y <- matrix(rnorm(m * n), nrow = m)
  var_qual <- rnorm(n)

  obj <- new_sanssouci_data(Y = Y, X = var_qual)

  test_sanssouci_data_class(obj = obj, Y = Y, groups_to_permute = var_qual,
                            X = var_qual, m = nrow(Y), n = ncol(Y),
                            type = "Continuous case, correlation test",
                            contrast_name = "Correlation test",
                            test_fun_name = "row_pearson_correlation_tests",
                            test_fun = row_pearson_correlation_tests,
                            test_fc = TRUE
  )

  ## slots for the linear model are NULL
  expect_null(obj$C)
  expect_null(obj$truth)
  expect_null(get_truth(obj))
})

test_that("Constructor warns when p_values are provided along Y", {
  m <- 54
  n <- 132
  set.seed(20261130)
  Y <- matrix(rnorm(m * n), nrow = m)
  var_qual <- rnorm(n)
  already_pval <- runif(m)

  expect_warning(
    new_sanssouci_data(Y = Y, X = var_qual, p_values = already_pval),
    "p_values is provided as well as Y"
  )
  obj <- suppressWarnings(
    new_sanssouci_data(Y = Y, X = var_qual, p_values = already_pval)
  )
  test_sanssouci_data_class(obj = obj, Y = Y, groups_to_permute = var_qual,
                            X = var_qual, m = nrow(Y), n = ncol(Y),
                            type = "Continuous case, correlation test",
                            contrast_name = "Correlation test",
                            test_fun_name = "row_pearson_correlation_tests",
                            test_fun = row_pearson_correlation_tests,
                            test_fc = TRUE
  )

  ## Y-based p-values are used, not the provided ones
  expect_false(any(get_p_values(obj) == already_pval))
})

test_that("Constructor messages when X is missing (one-sample case)", {
  m <- 54
  n <- 132
  set.seed(20261130)
  Y <- matrix(rnorm(m * n), nrow = m)

  ## missing 'groups' variable (see note in the test below)
  expect_message(
    res <- new_sanssouci_data(Y = Y),
    "No design matrix provided: one-sample tests will be performed"
  )
  obj <- suppressMessages(
    new_sanssouci_data(Y = Y)
  )
  test_sanssouci_data_class(obj = obj, Y = Y, groups_to_permute = rep(1, n),
                            X = rep(1, n), m = m, n = n,
                            type = "1 sample",
                            contrast_name = "One sample test",
                            test_fun_name = "row_z_tests",
                            test_fun = row_z_tests,
                            test_fc = FALSE
  )
})

test_that("Constructor messages about ties in the continuous case", {
  m <- 54
  n <- 132
  set.seed(20260605)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- c(rep(0, 5), rnorm(n - 5)) # ties + continuous values -> message

  expect_message(
    obj <- new_sanssouci_data(Y = Y, X = groups),
    "Ties were detected in the grouping variable"
  )

  test_sanssouci_data_class(obj = obj, Y = Y, groups_to_permute = groups,
                            X = groups, m = m, n = n,
                            type = "Continuous case, correlation test",
                            contrast_name = "Correlation test",
                            test_fun_name = "row_pearson_correlation_tests",
                            test_fun = row_pearson_correlation_tests,
                            test_fc = TRUE
  )
})

test_that("Constructor rejects a matrix X without a contrast matrix", {
  m <- 54
  n <- 132
  set.seed(20260606)
  Y <- matrix(rnorm(m * n), nrow = m)
  X <- matrix(1, nrow = n, ncol = 2)

  expect_error(
    new_sanssouci_data(Y = Y, X = X),
    "If contrast is NULL, please provide a vector for X"
  )
})

test_that("Constructor rejects a matrix contrast without a matrix X", {
  m <- 54
  n <- 132
  set.seed(20260606)
  Y <- matrix(rnorm(m * n), nrow = m)
  contrast <- matrix(1, nrow = n, ncol = 2)

  expect_error(
    new_sanssouci_data(Y = Y, contrast = contrast),
    "'X' must be a matrix"
  )
})

test_that("Correctness of the constructor in the linear model case", {
  m <- 54
  n <- 132
  p <- L <- 2
  D <- m / L
  set.seed(20261130)
  X <- matrix(0, nrow = p, ncol = n)
  X[1, ] <- 1
  X[-1, ] <- runif(n * (p - 1), min = 0, max = 3)
  beta <- matrix(0, nrow = D, ncol = p)
  epsilons <- matrix(rnorm(n * D), nrow = D, ncol = n)
  Y <- beta %*% X + epsilons
  C <- matrix(c(1, 0, 0, 1), nrow = L, ncol = p)

  obj <- new_sanssouci_data(Y = Y, X = t(X), contrast = C)

  test_sanssouci_data_class(obj = obj, Y = Y,
                            groups_to_permute = matrix(1:n, ncol = 1),
                            X = t(X), m = m, n = n,
                            type = "linear model",
                            contrast_name = c("contrast 1", "contrast 2"),
                            test_fun_name = "row_lm_test",
                            test_fun = row_lm_test,
                            test_fc = TRUE, C = C
  )
})

test_that("Constructor keeps user-provided contrast names in the linear model", {
  m <- 54
  n <- 132
  p <- L <- 2
  D <- m / L
  set.seed(20260608)
  X <- matrix(0, nrow = p, ncol = n)
  X[1, ] <- 1
  X[-1, ] <- runif(n * (p - 1), min = 0, max = 3)
  epsilons <- matrix(rnorm(n * D), nrow = D, ncol = n)
  Y <- epsilons
  C <- diag(p)
  rownames(C) <- c("beta_0", "beta_1")

  obj <- new_sanssouci_data(Y = Y, X = t(X), contrast = C)
  expect_identical(obj$contrast_name, c("beta_0", "beta_1"))
  expect_identical(rownames(get_p_values(obj)), c("beta_0", "beta_1"))
  expect_identical(rownames(get_fold_changes(obj)), c("beta_0", "beta_1"))
})

test_that("Constructor validates the linear model inputs", {
  m <- 54
  n <- 132
  p <- 2
  D <- m / p
  set.seed(20260609)
  X <- matrix(0, nrow = p, ncol = n)
  X[1, ] <- 1
  X[-1, ] <- runif(n * (p - 1), min = 0, max = 3)
  epsilons <- matrix(rnorm(n * D), nrow = D, ncol = n)
  Y <- epsilons
  C <- diag(p)

  expect_error(
    new_sanssouci_data(Y = Y, X = as.data.frame(t(X)), contrast = C),
    "'X' must be a matrix"
  )
  expect_error(
    new_sanssouci_data(Y = Y, X = t(X)[-1, ], contrast = C),
    "nrow\\(Y\\) must be equal to nrow\\(X\\)"
  )
  expect_error(
    new_sanssouci_data(Y = Y, X = t(X), contrast = diag(3)),
    "ncol\\(X\\) must be equal to ncol\\(C\\)"
  )
})

test_that("Constructor validates 'truth'", {
  m <- 54
  n <- 132
  set.seed(20260610)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)

  ## truth in {0, 1} is stored
  truth <- rbinom(m, 1, 0.5)
  obj <- new_sanssouci_data(Y = Y, X = groups, truth = truth)
  expect_identical(get_truth(obj), truth)

  ## truth outside {0, 1} is rejected
  expect_error(
    new_sanssouci_data(Y = Y, X = groups, truth = truth + 1),
    "'truth' should consist only of '0' and '1' or distinct continuous values"
  )
})

## TODO-GD TODO-NEC TODO-PN : make unit test in struct case
test_that("Constructor with struct requires p-values", {
  expect_error(
    new_sanssouci_data(struct = list(forest_structure = list(1:4),
                                     leaf_list = list(1:4))),
    "Argument 'p_values' cannot be NULL if 'struct' is not NULL"
  )

  struct <- list(forest_structure = list(1:4),
                 leaf_list = list(1:4))
  p_values <- runif(1:10)

  expect_warning(
    obj <- new_sanssouci_data(struct = struct,
                       p_values = p_values, Y = 1),
    paste("Arguments 'Y', 'X', 'contrast', 'test_fun' not used if 'struct' is",
          "not NULL")
  )

  expect_identical(get_struct(obj), struct)
  expect_identical(get_p_values(obj), p_values)

})

## make unit test in two sample case (using by default welch and
## user define with wilcoxon)
test_that("Correctness of the constructor in the two sample case", {
  m <- 54
  n <- 132
  set.seed(20261130)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- sample(0:1, n, replace = TRUE)

  obj <- new_sanssouci_data(Y = Y, X = groups)

  test_sanssouci_data_class(obj = obj, Y = Y,
                            groups_to_permute = groups,
                            X = groups, m = m, n = n,
                            type = "2 samples",
                            contrast_name = c("Group 1 vs group 0"),
                            test_fun_name = "row_welch_tests",
                            test_fun = row_welch_tests,
                            test_fc = TRUE
  )

  ## test with wilcoxon -> test input
  obj <- new_sanssouci_data(Y = Y, X = groups, test_fun = row_wilcoxon_tests)

  test_sanssouci_data_class(obj = obj, Y = Y,
                            groups_to_permute = groups,
                            X = groups, m = m, n = n,
                            type = "2 samples",
                            contrast_name = c("Group 1 vs group 0"),
                            test_fun_name = "row_wilcoxon_tests",
                            test_fun = row_wilcoxon_tests,
                            test_fc = TRUE
  )
})

test_that("Error in test function -> to be improved", {
  m <- 54
  n <- 132
  set.seed(20261130)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- sample(0:1, n-10, replace = TRUE)

  ## expect X and Y same number of observation
  expect_error(obj <- new_sanssouci_data(Y = Y, test_fun = t.test))

  ## expect

})


####### testthat on getter #######

test_that("Print method outputs a summary of the object", {
  m <- 54
  n <- 132
  set.seed(20260611)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)

  out <- paste(capture.output(print(obj)), collapse = "\n")
  expect_match(out, "^'sanssouci_data' object:")
  expect_match(out, "Number of hypotheses")
  expect_match(out, "Number of observations")
  expect_match(out, "Continuous case, correlation test")
  expect_match(out, "row_pearson_correlation_tests")

  out_verbose <- paste(capture.output(print(obj, verbose = TRUE)),
                       collapse = "\n")
  expect_match(out_verbose, "Data:")

  obj_truth <- new_sanssouci_data(Y = Y, X = groups, truth = rbinom(m, 1, 0.5))
  out_truth <- paste(capture.output(print(obj_truth)), collapse = "\n")
  expect_match(out_truth, "false null hypotheses")
})

test_that("'get_*' methods round-trip on a fitted-free object", {
  m <- 54
  n <- 132
  set.seed(20260612)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)

  expect_identical(get_y(obj), Y)
  expect_identical(get_p_values(obj), obj$p_values)
  expect_identical(get_fold_changes(obj), obj$estimates)
  expect_identical(get_groups_to_permute(obj), groups)
  expect_identical(get_truth(obj), NULL)
  expect_identical(get_struct(obj), NULL)
  expect_identical(get_n_hyp(obj), m)
  expect_equal(get_n_obs(obj), n)
  expect_identical(get_test_fun(obj), row_pearson_correlation_tests)
  expect_identical(get_test_type(obj), "Continuous case, correlation test")
  expect_identical(get_test_fun_name(obj), "row_pearson_correlation_tests")
})

test_that("'set_struct.sanssouci_data' sets a dyadic structure", {
  ## TODO-GD : check this test please :D
  m <- 54
  n <- 132
  set.seed(20260613)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)

  ## from a window size
  obj_s <- set_struct(obj, s = 4)
  struct <- get_struct(obj_s)
  expect_identical(names(struct), c("leaf_list", "forest_structure"))
  expect_equal(unlist(struct$leaf_list), seq_len(m))
  expect_equal(length(struct$leaf_list), 14) # 13 leaves of size 4 + 1 of size 2
  expect_equal(length(struct$forest_structure), 5)

  ## from a height
  obj_h <- set_struct(obj, H = 3)
  expect_equal(length(get_struct(obj_h)$leaf_list), 4)

  ## from an explicit leaf list
  leaf_list <- list(1:4, 5:8)
  obj_l <- set_struct(obj, leaf_list = leaf_list, flavor = 2)
  expect_identical(get_struct(obj_l)$leaf_list, leaf_list)
})

###### testthat fit.sanssouci_data ######

test_that("'fit' invalidates alpha", {
  m <- 54
  n <- 132
  set.seed(20260614)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)

  expect_error(fit(obj, alpha = -0.1),
               "Argument 'alpha' should be a numeric value in \\[0,1\\]")
  expect_error(fit(obj, alpha = 1.5),
               "Argument 'alpha' should be a numeric value in \\[0,1\\]")
  expect_error(fit(obj, alpha = "alpha"),
               "Argument 'alpha' should be a numeric value in \\[0,1\\]")
})

test_that("'fit' returns a ref_family_kfwer object in the kFWER setting", {
  m <- 54
  n <- 132
  set.seed(20260615)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)

  res <- fit(obj, alpha = 0.1, setting = "kFWER", method = "Simes")
  expect_s3_class(res, "ref_family_kfwer")
  expect_identical(res$parameters$setting, "kFWER")
  expect_identical(res$parameters$alpha, 0.1)
  expect_identical(res$parameters$method, "Simes")
  expect_identical(get_p_values(obj), get_p_values(res))

  expect_identical(res,
                   fit_kfwer(obj, alpha = 0.1, method = "Simes"))
})

test_that("'structured' return ref_family_struct", {
  m <- 54
  n <- 132
  set.seed(20260616)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)
  obj <- set_struct.sanssouci_data(obj, s = 3)

  ## fit_structured currently falls back to the kFWER implementation
  ## and inherits its 'method' list, so 'trivial' is rejected by match.arg
  res_fit_str <- fit(obj, alpha = 0.1, setting = "structured",
               method = "trivial", adapt = FALSE)

  expect_identical(res_fit_str,
                   fit_structured(obj, alpha = 0.1, method = "trivial",
                                  adapt = FALSE))
})

test_that("'fit_levelsets' are not available yet", {
  m <- 54
  n <- 132
  set.seed(20260616)
  Y <- matrix(rnorm(m * n), nrow = m)
  groups <- rnorm(n)
  obj <- new_sanssouci_data(Y = Y, X = groups)

  ## fit_levelsets is no currently implemented
  expect_error(fit(obj, alpha = 0.1, setting = "level sets"))

  ## the level sets setting is not implemented yet
  expect_error(
    fit_levelsets(obj, alpha = 0.1),
    "not currently available"
  )
})


