drawn_fills <- function(widget, panel) {
  layout <- msaview_layout(widget)
  p <- row_panel_plot(layout$row_panels[[panel]], layout, 3)
  ggplot2::ggplot_build(p)$data[[1]]$fill
}

strip_widget <- function(values, ...) {
  msaview(c(A = "MKAA", B = "MKAT", C = "MRAA")) +
    geom_msa_rowdata(data.frame(label = c("A", "B", "C"), k = values)) +
    geom_msa_strip("k", ...)
}

# the strip's colors in the figure against the viewer's
expect_viewer_colors <- function(widget) {
  cells <- msaview_layout(widget)$row_panels[[1]]$cells
  drawn <- expect_no_warning(drawn_fills(widget, 1))
  off <- abs(grDevices::col2rgb(drawn) - grDevices::col2rgb(cells$color))
  expect_lte(max(off), 16)
}

test_that("a log ramp draws data holding 0 or a negative as the viewer does", {
  expect_viewer_colors(strip_widget(c(0, 10, 1000), type = "log"))
  expect_viewer_colors(strip_widget(c(-3, 10, 1000), type = "log"))
  expect_viewer_colors(strip_widget(c(0, 10, 1000), type = "log", domain_min = 1))
  expect_viewer_colors(strip_widget(c(0, 10, 1000), type = "log", domain_min = 0))
  expect_viewer_colors(strip_widget(c(0, 0.2, 0.5), type = "log"))
  expect_viewer_colors(strip_widget(c(0, -1, 0), type = "log"))
})

test_that("one value under a given domain keeps the domain's key", {
  widget <- strip_widget(c(100, 100, 100), type = "linear", domain_min = 0,
                         domain_max = 100)
  layout <- msaview_layout(widget)
  panel <- layout$row_panels[[1]]
  mapping <- fill_mapping(panel$title, panel$cells$key, panel$cells$color, layout)
  expect_equal(mapping$scale$limits, c(0, 100))
})

panel_mapping <- function(widget, i) {
  layout <- msaview_layout(widget)
  panel <- layout$row_panels[[i]]
  fill_mapping(panel$title, panel$cells$key, panel$cells$color, layout)
}

test_that("a categorical strip keeps its colors beside a ramp of its field", {
  widget <- strip_widget(c(2, 1, 3)) + geom_msa_strip("k", type = "linear")
  expect_viewer_colors(widget)
})

test_that("a value that is no number does not cost a ramp its legend", {
  widget <- msaview(c(A = "MKAA", B = "MKAT", C = "MRAA", D = "MRAT", E = "MRAT")) +
    geom_msa_rowdata(data.frame(label = c("A", "B", "C", "D", "E"),
                                k = c("0", "33.33", "n/a", "100", "66.67"))) +
    geom_msa_strip("k", type = "linear",
                   range = c("black", "white", "black", "white"))
  expect_true(is.numeric(panel_mapping(widget, 1)$key))
})

test_that("two ramps of one title each keep their own ends and labels", {
  widget <- msaview(c(A = "MKAA", B = "MKAT", C = "MRAA")) +
    geom_msa_rowdata(data.frame(label = c("A", "B", "C"), a = c(0, 40, 100),
                                b = c(20, 35, 60), c = c(50, 50, 50))) +
    geom_msa_strip("a", type = "linear", title = "x") +
    geom_msa_strip("b", type = "linear", title = "x") +
    geom_msa_strip("c", type = "linear", title = "x")
  scale <- panel_mapping(widget, 2)$scale
  expect_equal(scale$limits, c(20, 60))
  expect_equal(scale$labels, c("20", "60"))
  expect_equal(panel_mapping(widget, 3)$scale$labels, "50")
})

test_that("a domain of one point splits the colors at it", {
  expect_viewer_colors(strip_widget(c(1, 4, 5), type = "linear",
                                    domain_min = 3, domain_max = 3))
})
