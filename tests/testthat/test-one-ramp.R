test_that("the one ramp with its title stays a key when its stops are poor", {
  widget <- msaview(c(A = "MKAA", B = "MKAT", C = "MRAA", D = "MRAT")) +
    geom_msa_rowdata(data.frame(label = c("A", "B", "C", "D"), k = c(0, 33.33, 66.67, 100))) +
    geom_msa_strip("k", type = "linear",
                   range = c("black", "white", "black", "white"))
  layout <- msaview_layout(widget)
  panel <- layout$row_panels[[1]]
  mapping <- fill_mapping(panel$title, panel$cells$key, panel$cells$color, layout)
  expect_true(is.numeric(mapping$key))
})

test_that("bars with a blank or unlisted value keep their swatches beside a ramp", {
  viewer_colors <- function(k, ...) {
    rows <- c("A", "B", "C", "D")
    widget <- msaview(stats::setNames(rep("MKAA", 4), rows)) +
      geom_msa_rowdata(data.frame(label = rows, k = k, g = 1:4)) +
      geom_msa_bar("g", fill = "k", ...) +
      geom_msa_strip("k", type = "linear")
    layout <- msaview_layout(widget)
    panel <- layout$row_panels[[1]]
    marks <- panel$marks[!is.na(panel$marks$key), ]
    expect_gt(nrow(marks), 0)
    mapping <- fill_mapping(panel$title, marks$key, marks$color, layout)
    expect_false(is.numeric(mapping$key))
    drawn <- mapping$scale$map(mapping$key)
    off <- abs(grDevices::col2rgb(drawn) - grDevices::col2rgb(marks$color))
    expect_lte(max(off[, marks$key != ""]), 1)
  }
  viewer_colors(c("1", "2", "", "3"))
  viewer_colors(c(1, 2, 3, 1), range = c(`1` = "red", `2` = "blue"))
})
