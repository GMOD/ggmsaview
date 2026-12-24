test_that("a factor of categories draws one color a level", {
  track <- geom_msa_track(data.frame(value = factor(c("H", "E", "H"))), name = "s",
                          mark = "rect")
  expect_equal(unclass(track$append$columnTracks[[1]]$values), c(2, 1, 2))
})
