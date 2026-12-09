#' Create an object of class 'ref_family_kfwer'
#'
#' @details
#' All parameters are "output" of [fit_kfwer] function. Type of parameters are
#' indicative for the package but there is no control in the function
#' `new_ref_family_kfwer`. Parameters could be NULL (but must be specified to
#'  NULL).
#'
#'
#' @param alpha A numeric
#' @param method A character
#' @param adapt A boolean
#' @param step_down A boolean
#' @param n_permutations A numeric
#' @param K A numeric
#' @param template A character
#' @param p_cdfs A list
#' @param p_values A matrix
#' @param thr A matrix
#' @param hat_m0 A numeric
#' @param lambda A numeric
#'
#' @return An object of class `ref_family_kfwer`
new_ref_family_kfwer <- function(alpha, method, adapt, step_down,
                                 n_permutations, K, template, p_cdfs,
                                 p_values, thr, hat_m0, lambda) {
  parameters <- list(
    setting = "kFWER",
    alpha = alpha,
    method = method,
    adapt = adapt,
    step_down = step_down,
    n_permutations = n_permutations,
    K = K,
    template = template,
    p_cdfs = p_cdfs
  )

  object <- list(
    parameters = parameters,
    p_values = p_values,
    thr = thr,
    hat_m0 = hat_m0,
    lambda = lambda
  )

  object <- structure(
    object,
    class = "ref_family_kfwer"
  )
}


#' `get_p_values`: get p-values
#'
#' @rdname ref_family_kfwer-methods
#' @param object An object of class `ref_family_kfwer`
#' @export
get_p_values.ref_family_kfwer <- function(object) {
  object$p_values
}

#' @describeIn all-generics Get thresholds
#' @param object An object. See individual methods for specifics
#' @export
get_thresholds <- function(object) UseMethod("get_thresholds")
#' `get_thresholds`: get thresholds of ref_family_kfwer
#'
#' @rdname ref_family_kfwer-methods
#' @param object An object of class `ref_family_kfwer`
#' @export
get_thresholds.ref_family_kfwer <- function(object) {
  object$thr
}

#' @describeIn all-generics Get template name
#' @param object An object. See individual methods for specifics
#' @export
get_templates <- function(object) UseMethod("get_templates")
#' `get_templates`: get template name
#'
#' @rdname ref_family_kfwer-methods
#' @param object An object of class `ref_family_kfwer`
#' @export
get_templates.ref_family_kfwer <- function(object) {
  object$parameters$template
}

#' @describeIn all-generics Get number of permutation for k-FWER and lambda
#' calibration method
#' @param object An object. See individual methods for specifics
#' @export
get_n_permutations <- function(object) UseMethod("get_n_permutations")
#' `get_n_permutations`: get number of permutation
#'
#' @rdname ref_family_kfwer-methods
#' @param object An object of class `ref_family_kfwer`
#' @export
get_n_permutations.ref_family_kfwer <- function(object) {
  object$parameters$n_permutations
}


#' Fit Joint Error Rate with k-Family Wise Error Rate
#'
#' @inheritParams fit.sanssouci_data
#' @export
fit_kfwer <- function(object, alpha, method, ...) UseMethod("fit_kfwer")

#' Fit Joint Error Rate with k-Family Wise Error Rate
#'
#' @inheritParams fit.sanssouci_data
#' @param method A character value:
#'
#'   - `"Simes"`: the Simes reference family (Goeman and Solari, 2011)
#'
#'   - `"lambda-calibration"`: calibration method of Blanchard et al. (2020).
#'
#'   - `"Heterogeneous Simes"`: not implemented yet.
#' @param n_permutations An integer value, the number of permutations to be
#'   performed for lambda-calibration. Defaults to 1000.
#' @param K An integer value in `[1,n_hypotheses]`, the size of the template.
#'   Defaults to `n_hypotheses`, the total number of hypotheses.
#' @param template A character value, the name of a threshold family:
#'
#'   - `Simes`: The linear template \eqn{\lambda \mapsto (\lambda k/m)_k}
#'   inspired by the Simes (1986) inequality.
#'
#'   - `Beta`: A family of thresholds that achieves marginal kFWER control under
#'   independence
#'
#'   - `Oracle` A family such that the associated bounds correspond to the true
#'   numbers/proportions of true/false positives. `truth` must be available in
#'   `object$truth`.
#'
#'   - `Notip` A learn family from Blain et al. 2023. Not currently implemented.
#'
#' @param p_cdfs list of cumulative distribution functions for
#' `method = "Heterogeneous Simes"`. Not use currently.
#'
#' @param max_step_down A numeric value, the maximum number of steps down to
#'   perform. Defaults to 10 (but the algorithm generally converges in 1 or 2
#'   steps). Please set `step_down = TRUE` to use it.
#' @param verbose A boolean value: should extra info be printed? Defaults to
#'   `FALSE`.
#' @param ... no used.
#'
#' @returns An object of class `ref_family_kfwer`.
#' @export
#'
#' @examples
#' data(expr_ALL, package = "sanssouci.data")
#' groups <- ifelse(colnames(expr_ALL) == "NEG", 0, 1)
#' table(groups)
#' a <- new_sanssouci_data(Y = expr_ALL, X = groups)
#'
#' res <- fit_kfwer(object = a, alpha = 0.1, method = "Simes")
#' res <- fit_kfwer(a,
#'   alpha = 0.1, method = "lambda-calibration",
#'   step_down = TRUE, n_permutations = 10
#' )
fit_kfwer.sanssouci_data <- function(object,
                                     alpha,
                                     method = c(
                                       "Simes",
                                       "lambda-calibration",
                                       "Heterogeneous Simes"
                                     ),
                                     adapt = FALSE,
                                     step_down = FALSE,
                                     n_permutations = NULL,
                                     K = get_n_hyp(object),
                                     template = c(
                                       "Simes", "Beta", "Oracle",
                                       "Notip"
                                     ),
                                     p_cdfs = NULL,
                                     max_step_down = ifelse(step_down, 10L, 0L),
                                     verbose = FALSE, ...) {
  method <- match.arg(method)
  template <- match.arg(template)

  if (mode(alpha) != "numeric" || alpha < 0 || alpha > 1) {
    stop("Argument 'alpha' should be a numeric value in [0,1]")
  }
  if (!is.null(p_cdfs) && method != "Heterogeneous Simes") {
    message("'p_cdfs' only used for method 'Heterogeneous Simes'.")
    p_cdfs <- NULL
  }


  if (!step_down) {
    max_step_down <- 0L
  }

  p_values <- get_p_values(object)

  m <- get_n_hyp(object)


  if (method == "Simes") {
    if (!is.null(n_permutations) && n_permutations != 0) {
      warning(
        "'n_permutations' is not used for method = 'Simes'.",
        "To performe calibration, please use",
        "method = 'lambda-calibration'"
      )
      n_permutations <- NULL
    }

    if (template != "Simes") {
      message("With method = 'Simes', template is set to 'Simes'")
      template <- "Simes"
    }


    if (K != m) {
      message("For the method = 'Simes', K is set to m.")
      K <- m
    }

    if (!adapt && !step_down) {
      hat_m <- m
    } else {
      ## todo
      hat_m <- m
    }

    thr <- simes$t(alpha, 1:hat_m, hat_m)
    lambda <- alpha # ou ici alpha ?
  } else if (method == "lambda-calibration") {
    ## check parameters
    if (template == "Notip") {
      stop("'Notip' template is not currently implemented. Come back soon ;)")
    }
    if (is.null(n_permutations)) {
      n_permutations <- 1000
      message(
        "For lambada-calibration, if n_permutations is null, then ",
        "n_permutations is set to 1000 by default."
      )
    }
    if (!is.numeric(n_permutations) ||
          (is.numeric(n_permutations) && n_permutations < 0)) {
      stop("n_permutations must be a positive integer")
    }

    row_test_fun <- get_test_fun(object)
    if (is.null(row_test_fun)) {
      stop(
        "Test function must be refered in new_sanssouci_data",
        "to compute lambda calibration.",
        "If you want method = 'lambda-calibration', please refer 'test' in",
        "new_sanssouci_data.",
        "If you want to use your own p-values, please use method = 'Simes'",
        "in fit_kfwer."
      )
    }

    ## getter on object
    Y <- get_y(object)
    alternative <- object$alternative
    type <- get_test_type(object)
    n_obs <- get_n_obs(object)
    groups <- get_groups_to_permute(object)


    ## core function
    if (!is.matrix(p_values)) {
      p_values <- matrix(p_values, nrow = 1)
      rownames(p_values) <- object$contrast_name # todo get_contrast_name ?
    }

    if (template == "Beta" && K == m) {
      message("For the template = 'Beta',  we recommend choosing K < m.")
    }
    if (template == "Simes" && K > m) {
      message("K does not need to be greater than m. K is set to", m, ".")
    }

    if (template %in% c("Simes", "Beta")) {
      if (n_permutations > 0) {
        t0 <- Sys.time()
        if (verbose) {
          cat("Randomization p-values...")
        }
        null_groups <- NULL
        if (type == "1 sample") { # sign-flipping
          null_groups <- replicate(
            n_permutations,
            rbinom(n_obs, 1, 0.5) * 2 - 1
          )
        } else if (type == "2 samples") { # permutation
          null_groups <- replicate(n_permutations, sample(groups)) ## todo
        } else if (type == "Continuous case, correlation test") {
          # continuous covariate
          null_groups <- replicate(n_permutations, sample(groups)) ## todo
        } else if (type == "linear model") {
          null_groups <- replicate(
            n_permutations,
            sample(1:n_obs, n_obs, replace = TRUE)
          )
        } else {
          stop("type is not defined please put an issue.")
        }
        p0 <- minibatch_row_test_fun(
          row_test_fun = row_test_fun, Y = Y,
          groups = null_groups,
          alternative = alternative,
          max_batch_size = 1e6, m = m
        )

        if (verbose) {
          dt <- Sys.time() - t0
          cat("done (", format(dt), ")\n", sep = "")
        }
        t0 <- Sys.time()
        if (verbose) {
          cat("Calibration...")
        }
        calib <- calibrate(
          p0 = p0, m = m, alpha = alpha,
          family = template, K = K,
          p = p_values,
          max_steps_down = max_step_down,
          piv_stat0 = NULL
        )

        thr <- calib$thr
        lambda <- calib$lambda
        hat_m <- m

        if (verbose) {
          dt <- Sys.time() - t0
          cat("done (", format(dt), ")\n", sep = "")
        }
      } else if (n_permutations == 0) {
        if (!adapt && !step_down) {
          hat_m <- m
        } else {
          ## todo
          hat_m <- m
        }

        obj_template <- switch(template,
          "Simes" = simes,
          "Beta" = beta
        )

        thr <- obj_template$t(alpha, 1:hat_m, hat_m)
        lambda <- alpha
      }
    } else if (template == "Oracle") {
      if (is.null(get_truth(object))) {
        stop("Please provide truth in new_sanssouci_data.")
      }
      hat_m <- m
      lambda <- NULL
      thr <- get_truth(object)
    }
  } else if (method == "Heterogeneous Simes") {
    stop("'Heterogeneous Simes' method not implemented yet")
  }

  ## create object
  object <- new_ref_family_kfwer(
    alpha = alpha,
    method = method,
    adapt = adapt,
    step_down = step_down,
    n_permutations = n_permutations,
    K = K,
    template = template,
    p_cdfs = p_cdfs,
    p_values = p_values,
    thr = thr,
    hat_m0 = hat_m,
    lambda = lambda
  )
  return(object)
}

#' Volcano plot for a `ref_family_kfwer` object
#'
#' @param x A `sanssouci_data` object used to obtain `ref_family_kfwer`.
#' @param ref_family_kfwer_obj A `ref_family_kfwer` object fitted from the
#' `sanssouci_data` object `x` (see [fit] for more detail).
#' @param contrast_name A character value, the selected contrast. Should be
#' chosen in `sanssouci_data$contrast_name`. This must be one of rownames of
#' `get_p_values(ref_family_kfwer_obj)` and `get_p_values(x)`.
#' @inheritParams volcano_plot.numeric
#'
#' @returns A ggplot2 object, the volcano plot.
#' @export
#'
#' @examples
#' data(expr_ALL, package = "sanssouci.data")
#' groups <- ifelse(colnames(expr_ALL) == "NEG", 0, 1)
#' table(groups)
#' ssd <- new_sanssouci_data(Y = expr_ALL, X = groups)
#'
#' res <- fit_kfwer(object = ssd, alpha = 0.1, method = "Simes")
#' volcano_plot(x = ssd, ref_family_kfwer_obj = res, p = 0.05, r = 0.5)
volcano_plot.sanssouci_data <- function(
  x,
  ref_family_kfwer_obj,
  contrast_name = x$contrast_name[1],
  p = 1, q = 1, r = 0,
  cex = c(0.4, 1.5),
  col = c("#33333333", "#FF0000", "#FF666633"),
  pch = 19, feature_label = "feature",
  ylim = NULL,
  ...
) {
  sanssouci_data <- x

  if (get_test_type(sanssouci_data) == "1 sample") {
    stop("Can't do a volcano plot for one-sample tests!")
  }

  if (!inherits(ref_family_kfwer_obj, "ref_family_kfwer")) {
    stop("'ref_family_kfwer_obj' must be a 'ref_family_kfwer' object.")
  }

  if (!(contrast_name %in% rownames(get_p_values(ref_family_kfwer_obj)))) {
    stop(paste(
      "Choose a contrast in",
      paste(rownames(get_p_values(ref_family_kfwer_obj)),
        collapse = ", "
      )
    ))
  }
  fold_changes <- get_fold_changes(sanssouci_data)[contrast_name, ]
  p_values <- get_p_values(sanssouci_data)[contrast_name, ]

  if (is.null(fold_changes)) {
    stop("'x' must
         provides a Fold Change vector contains in x$estimate.")
  }


  m <- sanssouci_data$n_dimensions
  stopifnot(m == length(fold_changes))
  stopifnot(m == length(p_values))
  p_values_bound <- get_p_values(ref_family_kfwer_obj)[contrast_name, ]
  thr <- get_thresholds(ref_family_kfwer_obj)[1:m]
  # we select at most m hypotheses here

  vp <- volcano_plot(
    x = fold_changes, p_values = p_values,
    thr = thr, p_values_bound = p_values_bound,
    p = p, q = q, r = r,
    cex = cex,
    col = col,
    pch = pch,
    feature_label = feature_label,
    ylim = ylim,
    add_signed_selections = TRUE # , ...
  )

  return(vp)
}
