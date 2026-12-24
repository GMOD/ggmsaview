test_that("a features color column keeps the names that scales and filters use", {
  spans <- convert_spans(data.frame(start = 1, end = 2, color = "red3"), "spans")
  expect_equal(spans[[1]]$color, "red3")
})
