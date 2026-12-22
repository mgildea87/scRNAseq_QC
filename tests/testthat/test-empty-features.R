empty_feature_fixture <- function() {
  rbind(
    allzero  = c(0, 0, 0),
    constant = c(2, 2, 2),
    varying  = c(0, 1, 3),
    negmean  = c(-1, 0, 1)
  )
}

testthat::test_that("drop_empty_features removes all-zero, zero-variance, and zero-mean rows", {
  result <- drop_empty_features(empty_feature_fixture(), "ADT")

  testthat::expect_identical(rownames(result$matrix), "varying")
  testthat::expect_identical(
    result$report$status,
    c("removed", "removed", "kept", "removed")
  )
  testthat::expect_identical(
    result$report$reason,
    c("all zero", "zero variance", NA, "mean zero")
  )
})

testthat::test_that("drop_empty_features gives the same result for sparse matrices", {
  dense_result <- drop_empty_features(empty_feature_fixture(), "ADT")
  sparse_result <- drop_empty_features(
    Matrix::Matrix(empty_feature_fixture(), sparse = TRUE), "ADT"
  )

  testthat::expect_identical(rownames(sparse_result$matrix), rownames(dense_result$matrix))
  testthat::expect_identical(sparse_result$report, dense_result$report)
})

testthat::test_that("drop_empty_features keeps a matrix with no empty features unchanged", {
  mat <- rbind(a = c(1, 2, 3), b = c(0, 5, 0))
  result <- drop_empty_features(mat, "HTO")

  testthat::expect_identical(rownames(result$matrix), c("a", "b"))
  testthat::expect_true(all(result$report$status == "kept"))
})

testthat::test_that("drop_empty_features errors when every feature is empty", {
  mat <- matrix(0, nrow = 2, ncol = 3, dimnames = list(c("a", "b"), NULL))
  testthat::expect_error(
    drop_empty_features(mat, "HTO filtered"),
    "no non-empty features"
  )
})
