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

two_hosts <- function() {
  msaview(c(A = "MKAA", B = "MKAT", C = "MRAA")) +
    geom_msa_rowdata(data.frame(label = c("A", "B", "C"), host = c("duck", "goose", "duck")))
}

drawn_fills <- function(widget, panel) {
  layout <- msaview_layout(widget)
  p <- row_panel_plot(layout$row_panels[[panel]], layout, 3)
  ggplot2::ggplot_build(p)$data[[1]]$fill
}

test_that("a strip keeps its colors beside labels colored by the same field", {
  strip <- geom_msa_strip("host", range = "set1")
  alone <- drawn_fills(two_hosts() + strip, 1)
  beside <- drawn_fills(two_hosts() + scale_row_color("host") + strip, 1)
  expect_equal(beside, alone)
})

test_that("spans with their own colors and one name keep each color", {
  gff <- data.frame(row = c("A", "B"), start = 1, end = 3, name = "v",
                    color = c("#ff0000", "#0000ff"))
  layout <- msaview_layout(msaview(c(A = "MKAA", B = "MKAT"), gff = gff))
  p <- ggplot2::ggplot() + mark_layers(layout)
  fills <- unlist(lapply(ggplot2::ggplot_build(p)$data, function(d) unique(d$fill)))
  expect_setequal(tolower(fills), c("#ff0000", "#0000ff"))
})

strip_of <- function(values) {
  msaview(c(A = "MKAA", B = "MKAT", C = "MRAA")) +
    geom_msa_rowdata(data.frame(label = c("A", "B", "C"), k = values)) +
    geom_msa_strip("k", type = "linear")
}

test_that("a ramp over one value draws in the viewer's color", {
  widget <- strip_of(c(3, 3, 3))
  cells <- msaview_layout(widget)$row_panels[[1]]$cells
  expect_no_error(fills <- drawn_fills(widget, 1))
  expect_equal(tolower(fills), tolower(cells$color))
})

test_that("a viridis track keeps its ramp", {
  layout <- msaview_layout(
    msaview(c(a = strrep("M", 50))) +
      geom_msa_track(data.frame(value = seq(0, 1, length.out = 50)), name = "s",
                     mark = "rect", type = "linear")
  )
  cells <- Filter(function(t) t$name == "s", layout$tracks)[[1]]$cells
  mapping <- fill_mapping("s", cells$key, cells$color, layout)
  expect_true(is.numeric(mapping$key))
})

test_that("a narrow ramp is not stretched to its rounded labels", {
  widget <- strip_of(c(41.12, 41.34, 41.55))
  cells <- msaview_layout(widget)$row_panels[[1]]$cells
  drawn <- grDevices::col2rgb(drawn_fills(widget, 1))
  expect_lte(max(abs(drawn - grDevices::col2rgb(cells$color))), 8)
})

test_that("one named color is a color, not a palette name", {
  scale <- color_members(range = c(duck = "red"))$scale
  expect_null(scale$scheme)
  expect_equal(unclass(scale$range), "red")
})

test_that("the figure leaves out a tree, labels and letters switched off", {
  widget <- msaview(c(A = "MKAA", B = "MKAT"), "(A:1,B:1);",
                    labels = list(show = FALSE), branches = list(show = FALSE),
                    residues = list(letters = list(show = FALSE)))
  p <- msaview_plot(widget, tracks = FALSE)
  expect_false(inherits(p, "patchwork"))
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], "")
  expect_false("GeomText" %in% geoms)
})

test_that("a row filter on a logical column keeps the rows it names", {
  widget <- msaview(c(A = "MKAA", B = "MKAT", C = "MRAA")) +
    geom_msa_rowdata(data.frame(label = c("A", "B", "C"), r = c(TRUE, FALSE, TRUE)))
  names_of <- function(layer) sort(msaview_layout(widget + layer)$rows$name)
  expect_equal(names_of(filter_msa_rows("r", values = TRUE)), c("A", "C"))
  expect_equal(names_of(filter_msa_rows("r", equal = FALSE)), "B")
  expect_equal(names_of(filter_msa_rows("r", exclude = TRUE)), "B")
})

test_that("a row filter's bound given as text is a number, and a date warns", {
  expect_equal(convert_data_filter(list(field = "y", gte = "2005"))$gte, 2005)
  expect_warning(convert_data_filter(list(field = "d", gte = as.Date("2004-01-01"))),
                 "compare numbers")
})

test_that("an R color name CSS lacks reaches the viewer as hex", {
  expect_equal(css_color(c("gray80", "firebrick3", "green", "#abc", NA)),
               c("#CCCCCC", "#CD2626", "green", "#abc", NA))
  strip <- geom_msa_strip("host", range = c(duck = "gray80"))
  expect_equal(unclass(strip$append$rowPanels[[1]]$encoding$color$scale$range), "#CCCCCC")
  highlight <- geom_msa_highlight(start = 1, end = 2, color = "gray50")
  expect_equal(highlight$append$highlights[[1]]$color, "#7F7F7F")
})

test_that("sequences the viewer leaves out are named in a warning", {
  expect_warning(msaview(c(a = "MK", a = "MR", b = "MK")), "'a' more than once")
  expect_warning(msaview(c(A = "MK", B = "MR", E = "MK"), "(A:1,B:1);"), "no tip 'E'")
  expect_no_warning(msaview(c("A x" = "MK", B = "MR"), "(A_x:1,B:1);"))
  expect_no_warning(msaview(c("O'Brien" = "MK", B = "MR"), "('O''Brien':1,B:1);"))
})

test_that("a highlight or domains argument that is ignored warns", {
  df <- data.frame(start = 1, end = 2)
  expect_warning(geom_msa_highlight(df, color = "red", label = "x"), "ignores label, color")
  expect_warning(geom_msa_highlight(columns = 1, color = "red"), "ignores color")
  expect_warning(msaview(c(a = "MK")) + geom_msa_highlight(columns = 1) +
                   geom_msa_highlight(columns = 2), "replace")
  expect_warning(geom_msa_domains("x", gff_url = "http://example.org/a.gff"), "ignores gff")
})
