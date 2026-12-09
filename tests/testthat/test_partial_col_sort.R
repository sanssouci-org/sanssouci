gen_mat <- function(p, n, decreasing = FALSE) {
  mat <- mat_sort <- matrix(nrow = n, ncol = p)
  for (pp in seq(p)) {
    vec <- rnorm(n)
    mat[, pp] <- vec
    mat_sort[, pp] <- sort(vec, decreasing = decreasing)
  }
  return(list(mat = mat, mat_sort = mat_sort))
}
test_that("Consistency test of partial_col_sort", {
  MAT <- gen_mat(p = 2, n = 10, decreasing = FALSE)
  sorted_mat <- partial_col_sort(MAT$mat)
  expect_identical(sorted_mat, MAT$mat_sort)

  k <- sample(seq_len(nrow(MAT$mat)), 1)
  sorted_mat <- partial_col_sort(MAT$mat, k = k)
  expect_identical(sorted_mat, MAT$mat_sort[seq(k), ])
})
test_that("Consistency test of partial_col_sort_desc", {
  MAT <- gen_mat(p = 2, n = 10, decreasing = TRUE)
  sorted_mat <- partial_col_sort_desc(MAT$mat)
  expect_identical(sorted_mat, MAT$mat_sort)

  k <- sample(seq_len(nrow(MAT$mat)), 1)
  sorted_mat <- partial_col_sort_desc(MAT$mat, k = k)
  expect_identical(sorted_mat, MAT$mat_sort[seq(k), ])
})
