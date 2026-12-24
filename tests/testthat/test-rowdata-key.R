test_that("a row_data key may be a column number", {
  table <- convert_row_data(data.frame(label = c("a", "b"), host = c("x", "y")), key = 1)
  expect_named(table, c("a", "b"))
})
