test_that("no row is called missing where the viewer draws it", {
  expect_no_warning(msaview(c(A = "MK", B = "MR", C = "MK"), "((A:1,\nB:1):1,\nC:1);"))
  expect_no_warning(msaview("> A\nMK\n> B\nMR", "(A:1,B:1);"))
  expect_no_warning(msaview(c(A = "MK"), "A;"))
})

test_that("headers with no name do not warn of a repeated one", {
  expect_no_warning(msaview(">\nMK\n>\nMR\n>b\nMM"))
})
