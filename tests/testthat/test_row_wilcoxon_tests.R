context("Calculation of Wilcoxon test statistics and p-values")

test_that("row_wilcoxon_tests <=> wilcox.test", {
  p <- 53
  n <- 35
  ## null distribution
  mat <- matrix(rnorm(p * n), ncol = n)
  groups <- rbinom(n, 1, 1 / 3)

  alt <- sample(c("two.sided", "greater", "less"), 1)
  fwt <- row_wilcoxon_tests(mat = mat, groups = groups, alternative = alt)

  # Ordinary Wilcoxon test (reasonably fast for small number of tests)
  wt <- apply(mat, 1, FUN = function(x) {
    wt <- wilcox.test(x[groups == 1], x[groups == 0],
      alternative = alt,
      exact = FALSE
    ) ## test stat large if "1 > 0"
    c(wt$p.value, wt$statistic)
  })
  dwt <- as.data.frame(t(wt))
  names(dwt) <- c("p.value", "statistic")
  expect_equal(fwt$p_value, dwt$p.value)
  expect_equal(fwt$statistic, dwt$statistic)
})


test_that("row_wilcoxon_tests <=> wilcox.test (several contrasts at a time)", {
  p <- 15
  n <- 35
  mat_small <- matrix(rnorm(p * n), ncol = n)
  alt <- sample(c("two.sided", "greater", "less"), 1)
  groups_mat <- replicate(10, rbinom(n, 1, 1 / 3))
  fwt <- row_wilcoxon_tests(mat_small, groups = groups_mat, alternative = alt)

  # Ordinary Wilcoxon test (reasonably fast for small number of tests)
  nr <- nrow(mat_small)
  nc <- ncol(groups_mat)
  res <- matrix(NA_real_, nr, nc)
  for (rr in seq_len(nr)) {
    xy <- mat_small[rr, ]
    for (cc in seq_len(nc)) {
      cp <- groups_mat[, cc]
      tt <- wilcox.test(xy[cp == 1],
        xy[cp == 0],
        alternative = alt,
        exact = FALSE
      ) ## test stat positive if "1 > 0"
      res[rr, cc] <- tt$p.value
    }
  }
  expect_equal(fwt$p_value, res)
})


test_that("Direction of 'alternative' in row_wilcoxon_tests", {
  p <- 30
  n <- 1000
  ## null distribution
  mat <- matrix(rnorm(p * n), ncol = n)
  groups <- rbinom(n, 1, 1 / 2)

  ## adding some signal
  i1 <- which(groups == 1)
  idx_greater <- 1:10
  idx_less <- 11:20
  idx_two_sided <- c(idx_greater, idx_less)
  idx_null <- setdiff(1:p, idx_two_sided)
  mat[idx_greater, i1] <- 1 + mat[idx_greater, i1]
  mat[idx_less, i1] <- -1 + mat[idx_less, i1]

  alt <- "two.sided"
  pval <- row_wilcoxon_tests(mat, groups = groups, alternative = alt)$p_value
  m0 <- mean(pval[idx_null])
  mg <- mean(pval[idx_greater])
  ml <- mean(pval[idx_less])
  mt <- mean(pval[idx_two_sided])
  expect_lt(mt, m0)
  expect_lt(ml, m0)
  expect_lt(mg, m0)

  alt <- "greater"
  pval <- row_wilcoxon_tests(mat, groups = groups, alternative = alt)$p_value
  m0 <- mean(pval[idx_null])
  mg <- mean(pval[idx_greater])
  ml <- mean(pval[idx_less])
  mt <- mean(pval[idx_two_sided])
  expect_lt(mg, m0)
  expect_gt(ml, m0)

  alt <- "less"
  pval <- row_wilcoxon_tests(mat, groups = groups, alternative = alt)$p_value
  m0 <- mean(pval[idx_null])
  mg <- mean(pval[idx_greater])
  ml <- mean(pval[idx_less])
  mt <- mean(pval[idx_two_sided])
  expect_gt(mg, m0)
  expect_lt(ml, m0)
})

### test for row_wicoxon_tests_v1
context("Calculation of Wilcoxon test statistics and p-values (V1)")

test_that("row_wilcoxon_tests_v1 <=> wilcox.test", {
  p <- 53
  n <- 35
  ## null distribution
  mat <- matrix(rnorm(p * n), ncol = n)
  groups <- rbinom(n, 1, 1 / 3)

  alt <- sample(c("two.sided", "greater", "less"), 1)
  fwt <- row_wilcoxon_tests_v1(mat = mat, groups = groups, alternative = alt)
  fwt1 <- row_wilcoxon_tests1_v1(mat = mat, groups = groups, alternative = alt)
  expect_equal(fwt, fwt1)

  # Ordinary Wilcoxon test (reasonably fast for small number of tests)
  wt <- apply(mat, 1, FUN = function(x) {
    wt <- wilcox.test(x[groups == 1], x[groups == 0],
      alternative = alt,
      exact = FALSE
    ) ## test stat large if "1 > 0"
    c(wt$p.value, wt$statistic)
  })
  dwt <- as.data.frame(t(wt))
  names(dwt) <- c("p.value", "statistic")
  expect_equal(fwt$p_value, dwt$p.value)
  expect_equal(fwt$statistic, dwt$statistic)
})


test_that("row_wilcoxon_tests <=> wilcox.test (several contrasts at a time)", {
  p <- 15
  n <- 35
  mat_small <- matrix(rnorm(p * n), ncol = n)
  alt <- sample(c("two.sided", "greater", "less"), 1)
  groups_mat <- replicate(10, rbinom(n, 1, 1 / 3))
  fwt <- row_wilcoxon_tests_v1(mat_small, groups = groups_mat,
                               alternative = alt)

  # Ordinary Wilcoxon test (reasonably fast for small number of tests)
  nr <- nrow(mat_small)
  nc <- ncol(groups_mat)
  res <- matrix(NA_real_, nr, nc)
  for (rr in seq_len(nr)) {
    xy <- mat_small[rr, ]
    for (cc in seq_len(nc)) {
      cp <- groups_mat[, cc]
      tt <- wilcox.test(xy[cp == 1],
        xy[cp == 0],
        alternative = alt,
        exact = FALSE
      ) ## test stat positive if "1 > 0"
      res[rr, cc] <- tt$p.value
    }
  }
  expect_equal(fwt$p_value, res)
})


test_that("correctness of row_wilcoxon_tests alternative", {
  p <- 30
  n <- 1000
  ## null distribution
  mat <- matrix(rnorm(p * n), ncol = n)
  groups <- rbinom(n, 1, 1 / 2)

  ## adding some signal
  i1 <- which(groups == 1)
  idx_greater <- 1:10
  idx_less <- 11:20
  idx_two_sided <- c(idx_greater, idx_less)
  idx_null <- setdiff(1:p, idx_two_sided)
  mat[idx_greater, i1] <- 1 + mat[idx_greater, i1]
  mat[idx_less, i1] <- -1 + mat[idx_less, i1]

  alt <- "two.sided"
  pval <- row_wilcoxon_tests_v1(mat, groups = groups, alternative = alt)$p_value
  m0 <- mean(pval[idx_null])
  mg <- mean(pval[idx_greater])
  ml <- mean(pval[idx_less])
  mt <- mean(pval[idx_two_sided])
  expect_lt(mt, m0)
  expect_lt(ml, m0)
  expect_lt(mg, m0)

  alt <- "greater"
  pval <- row_wilcoxon_tests_v1(mat, groups = groups, alternative = alt)$p_value
  m0 <- mean(pval[idx_null])
  mg <- mean(pval[idx_greater])
  ml <- mean(pval[idx_less])
  mt <- mean(pval[idx_two_sided])
  expect_lt(mg, m0)
  expect_gt(ml, m0)

  alt <- "less"
  pval <- row_wilcoxon_tests_v1(mat, groups = groups, alternative = alt)$p_value
  m0 <- mean(pval[idx_null])
  mg <- mean(pval[idx_greater])
  ml <- mean(pval[idx_less])
  mt <- mean(pval[idx_two_sided])
  expect_gt(mg, m0)
  expect_lt(ml, m0)
})
