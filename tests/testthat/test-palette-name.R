test_that("a palette name taken from a named vector is still a palette", {
  palettes <- c(host = "set1")
  expect_equal(color_members(range = palettes["host"])$scale$scheme, "set1")
})
