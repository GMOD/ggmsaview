test_that("a bound the viewer applies does not warn", {
  expect_no_warning(convert_data_filter(list(field = "y", gte = as.difftime(3, units = "days"))))
  expect_no_warning(convert_data_filter(list(field = "y", range = c(as.Date("2020-01-01"), NA))))
})
