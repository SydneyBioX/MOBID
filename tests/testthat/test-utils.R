test_that("ensure_binary_response coerces and orders levels", {
  fac <- factor(c("No", "Yes", "No"), levels = c("No", "Yes"))
  expect_identical(ensure_binary_response(fac), fac)

  chr <- c("No", "Yes", "No")
  expect_identical(levels(ensure_binary_response(chr)), c("No", "Yes"))

  expect_error(
    ensure_binary_response(c("No", "Maybe", "Yes")),
    "exactly two outcome values"
  )

  # A two-level factor outside the vocabulary follows its level order,
  # first level negative, as glm() does
  coerced <- ensure_binary_response(factor(c("A", "B")))
  expect_identical(levels(coerced), c("No", "Yes"))
  expect_identical(as.character(coerced), c("No", "Yes"))
  flipped <- ensure_binary_response(factor(c("A", "B"), levels = c("B", "A")))
  expect_identical(as.character(flipped), c("Yes", "No"))

  custom <- ensure_binary_response(
    c("control", "FGR", "FGR"),
    positive = "FGR",
    negative = "control"
  )
  expect_identical(levels(custom), c("No", "Yes"))
  expect_identical(as.character(custom), c("No", "Yes", "Yes"))
})

test_that("ensure_binary_response never guesses the positive class", {
  # Order of appearance must not decide the coding: the same labels in a
  # different order would otherwise flip the classes between cohorts
  expect_error(ensure_binary_response(c("tumour", "normal", "tumour")),
               "positive class")
  expect_error(ensure_binary_response(c("normal", "tumour")),
               "positive class")
  expect_identical(
    as.character(ensure_binary_response(c("tumour", "normal"),
                                        positive = "tumour")),
    c("Yes", "No")
  )
  # One recognised label settles the other
  expect_identical(
    as.character(ensure_binary_response(c("control", "sepsis", "control"))),
    c("No", "Yes", "No")
  )
  expect_error(ensure_binary_response(c(1, 2, 1)), "coded 0")
  expect_identical(as.character(ensure_binary_response(c(0, 1, 1))),
                   c("No", "Yes", "Yes"))
  expect_identical(as.character(ensure_binary_response(c(TRUE, FALSE))),
                   c("Yes", "No"))
})
