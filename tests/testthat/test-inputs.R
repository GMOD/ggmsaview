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

test_that("msaview_save() writes to a path under ~", {
  skip_on_os("windows")
  cli <- tempfile()
  writeLines(c("#!/bin/sh", 'while [ $# -gt 1 ]; do shift; done', 'echo "<svg/>" > "$1"'), cli)
  Sys.chmod(cli, "755")
  home <- tempfile()
  dir.create(home)
  old <- Sys.getenv("HOME")
  Sys.setenv(HOME = home)
  on.exit(Sys.setenv(HOME = old))
  msaview_save(msaview(c(a = "MKA")), "~/out.svg", cli = cli)
  expect_true(file.exists(file.path(home, "out.svg")))
})
