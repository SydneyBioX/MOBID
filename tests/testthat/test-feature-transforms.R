# Tests for feature transform registry and implementations

# Access internal functions via :::
.apply_feature_transform <- MOBID:::.apply_feature_transform
.apply_feature_transform_single <- MOBID:::.apply_feature_transform_single
.transform_registry <- MOBID:::.transform_registry
transform_none <- MOBID:::transform_none
transform_pairwise_ratios <- MOBID:::transform_pairwise_ratios
transform_pairwise_log_ratios <- MOBID:::transform_pairwise_log_ratios

test_that("register_feature_transform adds new transforms", {
  custom_transform <- function(x) x * 2
  register_feature_transform("test_doubler", custom_transform, "Doubles all values", overwrite = TRUE)

  reg <- feature_transform_registry()
  expect_identical(reg$test_doubler$fun, custom_transform)

  # Clean up
  rm("test_doubler", envir = .transform_registry)
})

test_that("transform_none returns input unchanged", {
  x <- matrix(1:12, nrow = 3, ncol = 4)
  colnames(x) <- paste0("F", 1:4)
  result <- transform_none(x)
  expect_identical(result, x)
})

test_that("transform_pairwise_ratios calls pairwise_col_diff", {
  x <- matrix(c(10, 20, 30, 40, 50, 60), nrow = 3, ncol = 2)
  colnames(x) <- c("A", "B")
  result <- transform_pairwise_ratios(x)

  expect_equal(ncol(result), 1)
  expect_equal(result[, 1], x[, "A"] - x[, "B"])
})

test_that("transform_pairwise_ratios generates all pairs", {
  x <- matrix(1:12, nrow = 3, ncol = 4)
  colnames(x) <- c("A", "B", "C", "D")
  result <- transform_pairwise_ratios(x)

  expected_pairs <- 4 * 3 / 2
  expect_equal(ncol(result), expected_pairs)
})

test_that("transform_pairwise_log_ratios computes log ratios", {
  x <- matrix(c(10, 20, 5, 10), nrow = 2, ncol = 2)
  colnames(x) <- c("A", "B")
  result <- transform_pairwise_log_ratios(x)

  expect_equal(ncol(result), 1)
  expect_equal(colnames(result)[1], "A--B")
  expect_equal(result[, 1], log(x[, "A"] / x[, "B"]))
})

test_that("transform_pairwise_log_ratios generates all pairs", {
  x <- matrix(abs(rnorm(12)) + 1, nrow = 3, ncol = 4)
  colnames(x) <- c("A", "B", "C", "D")
  result <- transform_pairwise_log_ratios(x)

  expected_pairs <- 4 * 3 / 2
  expect_equal(ncol(result), expected_pairs)
})

test_that(".apply_feature_transform applies transform to all matrices", {
  mat1 <- matrix(1:6, nrow = 3, ncol = 2)
  colnames(mat1) <- c("A", "B")
  mat2 <- matrix(7:12, nrow = 3, ncol = 2)
  colnames(mat2) <- c("A", "B")

  result <- .apply_feature_transform(list(mat1, mat2), "pairwise_ratios")

  expect_equal(ncol(result[[1]]), 1)
  expect_equal(ncol(result[[2]]), 1)
})

test_that(".apply_feature_transform works with none transform", {
  mat <- matrix(1:6, nrow = 3, ncol = 2)
  colnames(mat) <- c("A", "B")

  result <- .apply_feature_transform(list(mat), "none")

  expect_identical(result[[1]], mat)
})

test_that(".apply_feature_transform_single applies transform to single matrix", {
  x <- matrix(1:6, nrow = 3, ncol = 2)
  colnames(x) <- c("A", "B")

  result <- .apply_feature_transform_single(x, "pairwise_ratios")

  expect_equal(ncol(result), 1)
  expect_equal(colnames(result)[1], "A--B")
  expect_equal(result[, 1], x[, "A"] - x[, "B"])
})

test_that(".apply_feature_transform_single returns unchanged for none", {
  x <- matrix(1:6, nrow = 3, ncol = 2)
  colnames(x) <- c("A", "B")

  result <- .apply_feature_transform_single(x, "none")

  expect_identical(result, x)
})

test_that(".apply_feature_transform_single returns unchanged for single column", {
  x <- matrix(1:3, nrow = 3, ncol = 1)
  colnames(x) <- "A"

  # Should return unchanged since pairwise transform needs >= 2 features
  result <- .apply_feature_transform_single(x, "pairwise_ratios")

  expect_identical(result, x)
})
