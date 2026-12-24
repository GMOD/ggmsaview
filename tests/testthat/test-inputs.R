test_that("a factor of numbers draws the numbers, not its level codes", {
  track <- geom_msa_track(data.frame(value = factor(c("0.5", "2"))), name = "x")
  expect_equal(unclass(track$append$columnTracks[[1]]$values), c(0.5, 2))
  arcs <- data.frame(start = factor("10"), end = factor("20"), value = factor("0.9"))
  link <- geom_msa_track(name = "l", mark = "link", arcs = arcs)
  expect_equal(link$append$columnTracks[[1]]$arcs[[1]][c("start", "end", "value")],
               list(start = 10, end = 20, value = 0.9))
})

test_that("a row_data key that is no column is an error", {
  expect_error(geom_msa_rowdata(data.frame(label = "a", host = "x"), key = "sample"),
               "no 'sample' column")
})

test_that("a missing sequence is an error, not the residues N and A", {
  expect_error(msaview(c(a = "MKA", b = NA)), "sequence of 'b' is NA")
})
