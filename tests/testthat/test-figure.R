skip_if_not_installed("QuickJSR")
skip_if_not(has_bundle("js/msaview-core.js"), "scripts/build-js.mjs has not run")

msa <- ">human\nMKAANSE\n>mouse\nMKA-NSE\n>fish\nMRA-NSQ"
tree <- "((fish:1,mouse:1):1,human:2);"

test_that("rows come out in the tree's order with their visible columns", {
  lay <- msaview_layout(msaview(msa = msa, tree = tree))
  expect_equal(lay$rows$name, c("fish", "mouse", "human"))
  expect_equal(lay$rows$seq[3], "MKAANSE")
  expect_equal(lay$num_columns, 7)
  expect_true(lay$tree$by_length)
  expect_equal(sort(unique(c(lay$tree$segments$y, lay$tree$segments$yend))),
               c(1, 1.5, 2, 3))
})

test_that("a static scheme colors by letter, a dynamic one by column", {
  static <- msaview_layout(msaview(msa = msa, residues = "clustal"))
  expect_true(all(is.na(static$colors$col)))
  expect_match(static$colors$fill, "^#[0-9a-f]{6,8}$")
  dynamic <- msaview_layout(
    msaview(msa = msa, residues = "clustalx_protein_dynamic")
  )
  expect_false(anyNA(dynamic$colors$col))
})

test_that("a collapsed clade and hidden gaps reach the tables", {
  lay <- msaview_layout(
    msaview(msa = ">a\nMK-A\n>b\nMK-A\n>c\nMKWA", tree = "((a,b),c);",
            allowed_gappyness = 50)
  )
  expect_equal(lay$num_columns, 3)
})

test_that("domains and highlights land in visible columns", {
  gff <- "##gff-version 3\nhuman\tpfam\tdomain\t2\t4\t.\t.\t.\tName=Dom"
  w <- msaview(msa = msa, gff = gff) +
    geom_msa_highlight(row = "mouse", start = 4, end = 5, label = "site")
  lay <- msaview_layout(w)
  expect_equal(lay$domains$row, 1)
  expect_equal(c(lay$domains$start, lay$domains$end), c(2, 4))
  expect_equal(lay$domains$label, "Dom")
  expect_equal(c(lay$highlights$start, lay$highlights$end), c(5, 6))
  expect_equal(lay$highlights$label, "site")
})

test_that("R reads a URL the props name, since QuickJS fetches nothing", {
  fasta <- tempfile(fileext = ".fa")
  writeLines(msa, fasta)
  props <- inline_remote(list(
    msaUrl = paste0("file://", fasta),
    treeFilehandle = list(uri = paste0("file://", fasta))
  ))
  expect_equal(props$msa, msa)
  expect_null(props$msaUrl)
  expect_null(props$treeFilehandle)
})

test_that("highlight_columns draws as 1-based column highlights", {
  lay <- msaview_layout(msaview(msa = msa, highlight_columns = c(2, 3, 6)))
  expect_equal(lay$highlights$start, c(2, 6))
  expect_equal(lay$highlights$end, c(3, 6))
})

test_that("the plot builds, with the tree beside the alignment", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa, tree = tree, gff =
    "##gff-version 3\nhuman\tpfam\tdomain\t2\t4\t.\t.\t.\tName=Dom")
  p <- msaview_plot(w, tracks = "sequence-logo")
  expect_s3_class(p, "patchwork")
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, p, width = 6, height = 2)
  expect_gt(file.size(file), 1000)

  alone <- msaview_plot(msaview(msa = msa), tracks = FALSE)
  expect_s3_class(alone, "ggplot")
  built <- ggplot2::ggplot_build(alone)
  expect_true(any(vapply(built$data, function(d) "label" %in% names(d),
                         logical(1))))
})

test_that("bracket highlights draw a strip and outline their columns", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa) +
    geom_msa_highlight(start = 2, end = 6, label = "outer", mark = "bracket") +
    geom_msa_highlight(start = 3, end = 3, label = "inner", mark = "bracket") +
    geom_msa_highlight(start = 7, end = 7, label = "band")
  lay <- msaview_layout(w)
  expect_equal(lay$highlights$mark, c("bracket", "bracket", "band"))
  strip <- Filter(function(t) t$kind == "highlights", lay$tracks)[[1]]
  expect_equal(strip$id, "highlight-brackets")
  expect_equal(strip$bands$label, c("outer", "inner"))
  expect_equal(strip$bands$lane, c(0, 1))

  built <- ggplot2::ggplot_build(highlight_track(strip))
  expect_true(any(vapply(built$data, function(d)
    all(c("outer", "inner") %in% d$label), logical(1))))

  with_strip <- ggplot2::ggplot_build(alignment_plot(lay, FALSE, 2, TRUE))
  rects <- Filter(function(d) all(c("xmin", "fill") %in% names(d)),
                  with_strip$data)
  outlines <- do.call(rbind, lapply(rects, function(d) d[is.na(d$fill), ]))
  expect_equal(sort(outlines$xmin), c(1.5, 2.5))

  p <- msaview_plot(w, tracks = c("conservation", "highlight-brackets"))
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, p, width = 6, height = 3)
  expect_gt(file.size(file), 1000)
})

test_that("the layout lists every track, flagging the ones the viewer shows", {
  lay <- msaview_layout(msaview(msa = msa))
  ids <- vapply(lay$tracks, function(t) t$id, character(1))
  on <- vapply(lay$tracks, function(t) t$on, logical(1))
  expect_equal(ids, c("conservation", "property-conservation", "sequence-logo"))
  expect_equal(on, c(TRUE, TRUE, FALSE))
  expect_equal(nrow(lay$tracks[[1]]$bars), 7)
  logo <- lay$tracks[[3]]$letters
  expect_true(all(logo$ymax > logo$ymin))
  expect_lte(max(logo$ymax), lay$tracks[[3]]$max_bits)
})

test_that("a column track of your own reaches the figure", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa) +
    geom_msa_track(c(0.1, 0.5, 1, 0, 0, 0.2, 0.9), name = "score") +
    geom_msa_track(name = "pairs", mark = "link",
                   arcs = data.frame(start = 1, end = 5))
  lay <- msaview_layout(w)
  ids <- vapply(lay$tracks, function(t) t$id, character(1))
  expect_true(all(c("score", "pairs") %in% ids))
  arcs <- lay$tracks[[which(ids == "pairs")]]$arcs
  expect_equal(c(arcs$start, arcs$end), c(1, 5))
  p <- msaview_plot(w, tracks = c("score", "pairs", "sequence-logo"))
  # three track rows over the alignment, beside the row names; patchwork holds
  # the last panel outside its patches
  expect_length(p$patches$plots, 7)
  expect_error(msaview_plot(w, tracks = "nope"), "no track named 'nope'")
})

test_that("features and row panels come out as the mark the viewer draws", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  gff <- paste(
    "##gff-version 3",
    "human\tdemo\tgene\t1\t4\t.\t+\t.\tName=genA",
    "mouse\tdemo\tgene\t2\t6\t.\t.\t.\tName=genB",
    sep = "\n"
  )
  w <- msaview(msa = msa, gff = gff) +
    geom_msa_rowdata(data.frame(name = c("human", "mouse", "fish"),
                                clade = c("a", "a", "b"))) +
    geom_msa_strip("clade") +
    geom_msa_features(coordinates = "alignment", label = "Name")
  lay <- msaview_layout(w)
  # an arrow where the feature has a strand, a box where it has none
  expect_equal(sort(as.vector(table(lay$features$shapes$group))), c(4, 5))
  expect_false(lay$fill_cells)
  expect_equal(vapply(lay$row_panels, function(p) p$mark, ""),
               c("rect", "features"))
  expect_equal(lay$row_panels[[1]]$cells$row, 1:3)
  expect_equal(lay$row_panels[[1]]$title, "clade")
  expect_equal(lay$row_panels[[1]]$cells$key, c("a", "a", "b"))
  expect_setequal(unique(lay$features$shapes$key), c("genA", "genB"))
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, msaview_plot(w, tracks = FALSE), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("a bracket clade and the tree's scale bar reach the figure", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa, tree = tree) +
    geom_msa_clade(mrca = c("fish", "mouse"), tips = 2, mark = "bracket",
                   label = "pair", color = "#1565c0")
  lay <- msaview_layout(w)
  gutter <- lay$clade_gutter
  expect_equal(c(gutter$bars$first, gutter$bars$last), c(1, 2))
  expect_equal(gutter$labels$label, "pair")
  expect_gt(gutter$width, 0)
  expect_false(is.null(lay$tree$scale_bar$step))
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, msaview_plot(w, tracks = FALSE), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("a row encoding colors the names, the rows and the branches", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa, tree = tree) +
    geom_msa_rowdata(data.frame(name = c("human", "mouse", "fish"),
                                group = c("land", "land", "sea"))) +
    scale_row_color("group", channel = "labels") +
    scale_row_color("group", channel = "rows") +
    scale_row_color("group", channel = "branches")
  lay <- msaview_layout(w)
  expect_false(anyNA(lay$rows$label_color))
  expect_false(anyNA(lay$rows$tint))
  expect_gt(sum(!is.na(lay$tree$segments$color)), 0)
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, msaview_plot(w, tracks = FALSE), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("an NA in a layer's data frame takes the default", {
  lay <- msaview_layout(msaview(msa = msa) + geom_msa_highlight(
    data.frame(start = c(1, 3), end = c(2, 4), color = c(NA, "#123456"))))
  expect_equal(lay$highlights$color, c(NA, "#123456"))
})

test_that("residues decides who fills the cells", {
  gff <- "##gff-version 3\nhuman\tpfam\tdomain\t2\t4\t.\t.\t.\tName=Dom"
  layout_of <- function(...) msaview_layout(msaview(msa = msa, gff = gff, ...))
  domains <- layout_of()
  expect_false(domains$fill_cells)
  expect_false(domains$letter_mode)
  residues <- layout_of(residues = list(encoding = list(
    fill = list(field = "letter")
  )))
  expect_true(residues$fill_cells)
  expect_false(residues$letter_mode)
  letters <- layout_of(residues = list(encoding = list(color = list())))
  expect_false(letters$fill_cells)
  expect_true(letters$letter_mode)

  track <- function(channel) {
    w <- msaview(msa = msa) +
      geom_msa_track(values = "MKAAN", name = "t", mark = "text") +
      scale_residue_color(channel = channel)
    Filter(function(t) t$id == "t", msaview_layout(w)$tracks)[[1]]$cells$fill
  }
  expect_false(anyNA(track("fill")))
  expect_true(all(is.na(track("color"))))
})

test_that("features = FALSE leaves the overlay out and fills the cells", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  gff <- "##gff-version 3\nhuman\tpfam\tdomain\t2\t4\t.\t.\t.\tName=Dom"
  w <- msaview(msa = msa, gff = gff)
  expect_false(msaview_layout(w)$fill_cells)
  bare <- without_overlay(msaview_layout(w))
  expect_null(bare$features)
  expect_true(bare$fill_cells)
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, msaview_plot(w, features = FALSE), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

years <- data.frame(name = c("human", "mouse", "fish"),
                    year = c(2001, 2010, 2020), host = c("land", "land", "sea"))

test_that("a ramp's legend comes out as its stops and its two ends", {
  w <- msaview(msa = msa) + geom_msa_rowdata(years) +
    geom_msa_strip("year", type = "linear", range = "viridis",
                   domain_max = 2015)
  legend <- msaview_layout(w)$legends[[1]]
  expect_equal(legend$title, "year")
  expect_length(legend$value, 0)
  g <- legend$gradient
  expect_length(g$offset, 11)
  expect_equal(g$color[1], "#440154")
  expect_equal(c(g$min, g$max), c(2001, 2015))
  expect_equal(g$max_label, "≥2015")
  expect_false(g$log)
})

test_that("a ramp strip draws through a gradient scale over its ends", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa) + geom_msa_rowdata(years) +
    geom_msa_strip("year", type = "log", domain_min = 1000, domain_max = 3000)
  lay <- msaview_layout(w)
  expect_true(lay$legends[[1]]$gradient$log)
  p <- row_panel_plot(lay$row_panels[[1]], lay, 3)
  scale <- p$scales$get_scales("fill")
  expect_s3_class(scale, "ScaleContinuous")
  expect_equal(scale$get_limits(), log10(c(1000, 3000)))
  expect_equal(scale$get_labels(), c("1000", "3000"))
  built <- ggplot2::ggplot_build(p)
  tiles <- Filter(function(d) "fill" %in% names(d), built$data)[[1]]
  # ggplot2 interpolates between the 11 stops in Lab, the viewer along the
  # ramp's own table, so the two agree to a few units per channel
  drift <- abs(grDevices::col2rgb(tiles$fill) -
                 grDevices::col2rgb(lay$row_panels[[1]]$cells$color))
  expect_lte(max(drift), 12)
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, msaview_plot(w, tracks = FALSE), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("a log strip whose low end is 0 floors where the viewer does", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  small <- data.frame(name = years$name,
                      p = c(0.01, 0.1, 1)[seq_along(years$name)])
  w <- msaview(msa = msa) + geom_msa_rowdata(small) +
    geom_msa_strip("p", type = "log", domain_min = 0, domain_max = 1)
  lay <- msaview_layout(w)
  p <- row_panel_plot(lay$row_panels[[1]], lay, 3)
  scale <- p$scales$get_scales("fill")
  expect_s3_class(scale, "ScaleContinuous")
  expect_equal(scale$get_limits(), log10(c(0.01, 1)))
  expect_equal(ramp_ends(c(0, 100), TRUE, numeric())[1:2], c(1, 100))
})

test_that("a threshold strip keys each interval under its own label", {
  skip_if_not_installed("ggplot2")
  w <- msaview(msa = msa) + geom_msa_rowdata(years) +
    geom_msa_strip("year", type = "threshold", domain = c(2005, 2015),
                   labels = c("early", "mid", "late"))
  lay <- msaview_layout(w)
  legend <- lay$legends[[1]]
  expect_equal(legend$label, c("early", "mid", "late"))
  expect_equal(legend$value, c("< 2005", "2005 – 2015", "≥ 2015"))
  p <- row_panel_plot(lay$row_panels[[1]], lay, 3)
  scale <- p$scales$get_scales("fill")
  expect_equal(as.character(scale$get_breaks()), legend$value)
  expect_equal(unname(scale$get_labels()), legend$label)
})

test_that("a legend's note reaches the layout and prints when plotting", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa) + geom_msa_rowdata(years) +
    geom_msa_strip("year", type = "linear", domain_min = 2020,
                   domain_max = 2000)
  lay <- msaview_layout(w)
  expect_equal(lay$scale_problems$record, "rowPanels[0].encoding.color")
  expect_equal(lay$scale_problems$slot, "scale.domainMax")
  expect_match(lay$legends[[1]]$note, "domainMax is below domainMin")
  expect_message(msaview_plot(w), "year: domainMax is below domainMin")
})

test_that("a features track's spans reach the figure as the span mark", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  spans <- data.frame(start = c(1, 3, 6), end = c(4, 5, 7),
                      strand = c("+", NA, "-"),
                      type = c("helix", "strand", "helix"))
  w <- msaview(msa = msa) +
    geom_msa_track(spans, name = "SS", mark = "features", fill = "type",
                   label = "type", range = c(helix = "#e15759",
                                             strand = "#edc948"))
  lay <- msaview_layout(w)
  track <- Filter(function(t) t$kind == "features", lay$tracks)[[1]]
  expect_true(track$on)
  expect_equal(track$title, "type")
  # two strand arrows, five points each, and one box
  expect_equal(sort(as.vector(table(track$shapes$group))), c(4, 5, 5))
  expect_setequal(unique(track$shapes$key), c("helix", "strand"))
  expect_true(all(track$shapes$y >= 0 & track$shapes$y <= track$height))
  expect_equal(lay$legends[[1]]$value, c("helix", "strand"))

  built <- ggplot2::ggplot_build(track_plot(track, lay))
  polygons <- Filter(function(d) "group" %in% names(d) && "fill" %in% names(d),
                     built$data)[[1]]
  expect_setequal(unique(polygons$fill), c("#e15759", "#edc948"))
  p <- msaview_plot(w, tracks = "ss")
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, p, width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("a trimmed view draws the selected columns under their own numbers", {
  skip_if_not_installed("ggplot2")
  lay <- msaview_layout(msaview(msa = msa) + geom_msa_selection(3, 6, trim = TRUE))
  expect_equal(lay$num_columns, 4)
  expect_equal(lay$file_columns, 3:6)
  expect_equal(lay$rows$seq[1], "AANS")
  ruler <- column_ruler(lay$file_columns)
  expect_equal(ruler$labels, lay$file_columns[ruler$breaks])
  expect_equal(column_ruler(1:100)$labels, c(20, 40, 60, 80))
})

test_that("facet bands draw as brackets in the clade gutter", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa) + geom_msa_rowdata(years) +
    facet_msa_rows("host", sort = "sea")
  lay <- msaview_layout(w)
  expect_equal(lay$rows$name, c("fish", "human", "mouse"))
  gutter <- lay$clade_gutter
  expect_equal(gutter$labels$label, c("sea", "land"))
  expect_equal(c(gutter$bars$first, gutter$bars$last), c(1, 2, 1, 3))
  built <- ggplot2::ggplot_build(gutter_plot(gutter, lay, 3))
  expect_true(any(vapply(built$data, function(d)
    all(c("sea", "land") %in% d$label), logical(1))))
})

test_that("a filter and a sort reorder the rows the figure draws", {
  w <- msaview(msa = msa) + geom_msa_rowdata(years) +
    filter_msa_rows("year", range = c(2005, NA)) +
    arrange_msa_rows(desc("year"))
  expect_equal(msaview_layout(w)$rows$name, c("fish", "mouse"))
})

dnds <- c(0.4, 1.8, 0.2, 1.1, 0.9, 1.5, 0.1)

test_that("a text track keeps the colors its scale gives each letter", {
  lay <- msaview_layout(msaview(msa = msa) +
    geom_msa_track(values = "12312AB", name = "frame", mark = "text",
                   range = c("1" = "#aaaaaa", "2" = "#555555")))
  cells <- Filter(function(t) t$id == "frame", lay$tracks)[[1]]$cells
  expect_equal(cells$fill[cells$letter == "1"], c("#aaaaaa", "#aaaaaa"))
  expect_equal(cells$fill[cells$letter == "2"], c("#555555", "#555555"))
  expect_true(all(is.na(cells$fill[cells$letter %in% c("3", "A")])))
})

test_that("a bar track colors each bar through a threshold, listed in a legend", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa) +
    geom_msa_track(dnds, name = "dN/dS", domain_max = 2, type = "threshold",
                   domain = 1, range = c("#2c7fb8", "#d7301f"))
  lay <- msaview_layout(w)
  track <- Filter(function(t) t$id == "dn-ds", lay$tracks)[[1]]
  expect_equal(track$title, "dN/dS")
  expect_equal(track$bars$value, dnds / 2)
  expect_equal(track$bars$color[dnds > 1], rep("#d7301f", 3))
  expect_equal(track$bars$color[dnds < 1], rep("#2c7fb8", 4))
  legend <- Find(function(l) l$title == "dN/dS", lay$legends)
  expect_equal(legend$value, c("< 1", "≥ 1"))

  built <- ggplot2::ggplot_build(track_plot(track, lay))
  bars <- Filter(function(d) "ymax" %in% names(d), built$data)[[1]]
  expect_equal(bars$fill, track$bars$color)
  scale <- track_plot(track, lay)$scales$get_scales("fill")
  expect_equal(as.character(scale$get_breaks()), legend$value)
  # png, since the pdf device writes the legend's ≥ as >= with a warning
  file <- tempfile(fileext = ".png")
  ggplot2::ggsave(file, msaview_plot(w, tracks = "dn-ds"), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("a log bar track's heights follow the positive values", {
  lay <- msaview_layout(msaview(msa = msa) +
    geom_msa_track(c(1, 10, 100, 0, 1, 10, 100), name = "s", log = TRUE))
  bars <- Filter(function(t) t$id == "s", lay$tracks)[[1]]$bars
  expect_equal(bars$value, c(0, 0.5, 1, 0, 0, 0.5, 1))
  expect_equal(unique(bars$color), "#808080")
})

test_that("a rect track draws a cell per column in its scale's colors", {
  skip_if_not_installed("ggplot2")
  w <- msaview(msa = msa) +
    geom_msa_track(c(96, 94, 71, 48, NA, 80, 91), name = "pLDDT",
                   mark = "rect", type = "threshold", domain = c(50, 70, 90),
                   range = c("#ff7d45", "#ffdb13", "#65cbf3", "#0053d6"))
  lay <- msaview_layout(w)
  track <- Filter(function(t) t$id == "plddt", lay$tracks)[[1]]
  expect_true(track$on)
  expect_equal(track$cells$col, c(1, 2, 3, 4, 6, 7))
  expect_equal(track$cells$color[1:4],
               c("#0053d6", "#0053d6", "#65cbf3", "#ff7d45"))
  built <- ggplot2::ggplot_build(track_plot(track, lay))
  tiles <- Filter(function(d) "fill" %in% names(d), built$data)[[1]]
  expect_equal(tiles$fill, track$cells$color)
})

test_that("a link's own color wins over the scale its value reads", {
  skip_if_not_installed("ggplot2")
  w <- msaview(msa = msa) +
    geom_msa_track(name = "contacts", mark = "link", type = "linear",
                   range = c("#000000", "#ff0000"), domain_min = 0,
                   domain_max = 1,
                   arcs = data.frame(start = c(1, 2, 3), end = c(5, 7, 6),
                                     value = c(0, 1, 0.5),
                                     color = c(NA, NA, "#123456")))
  lay <- msaview_layout(w)
  arcs <- Filter(function(t) t$id == "contacts", lay$tracks)[[1]]$arcs
  expect_equal(arcs$color, c("#000000", "#ff0000", "#123456"))
  expect_equal(arcs$key, c("0", "1", NA))
  built <- ggplot2::ggplot_build(track_plot(
    Filter(function(t) t$id == "contacts", lay$tracks)[[1]], lay))
  paths <- do.call(rbind, Filter(function(d) "colour" %in% names(d),
                                 built$data))
  expect_setequal(unique(paths$colour), c("#123456", "#000000", "#FF0000"))
})

rows <- data.frame(name = c("human", "mouse", "fish"),
                   genome = c(3000, 2500, 1200),
                   host = c("land", "land", "sea"),
                   strain = c("H1", "M1", NA))

test_that("a bar panel's bars start at 0 and its axis labels the scale", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa, tree = tree) + geom_msa_rowdata(rows) +
    geom_msa_bar("genome", fill = "host", range = "dark2")
  lay <- msaview_layout(w)
  panel <- lay$row_panels[[1]]
  expect_equal(panel$mark, "bar")
  expect_equal(panel$header, "genome")
  expect_equal(panel$marks$row, 1:3)
  expect_equal(unique(panel$marks$base), 1)
  expect_equal(order(panel$marks$x), c(1, 2, 3))
  expect_equal(panel$marks$key, c("sea", "land", "land"))
  expect_equal(panel$axis$label, c("0", "1k", "2k", "3k"))
  expect_equal(panel$axis$at[1], 1)

  p <- row_panel_plot(panel, lay, 3)
  built <- ggplot2::ggplot_build(p)
  rects <- Filter(function(d) "xmin" %in% names(d), built$data)[[1]]
  expect_equal(rects$xmax, panel$marks$x)
  expect_equal(p$scales$get_scales("x")$get_labels(), panel$axis$label)
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, msaview_plot(w, tracks = FALSE), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("a log point panel and a text panel draw their rows", {
  skip_if_not_installed("ggplot2")
  w <- msaview(msa = msa, tree = tree) + geom_msa_rowdata(rows) +
    geom_msa_point("genome", log = TRUE, size = 4) +
    geom_msa_text("host", color = "host", range = c(land = "#8c510a",
                                                    sea = "#01665e"))
  lay <- msaview_layout(w)
  point <- lay$row_panels[[1]]
  expect_equal(point$size, 4)
  expect_true(all(is.na(point$marks$key)))
  expect_equal(unique(point$marks$color), "#808080")
  expect_equal(point$axis$label, "2k")
  text <- lay$row_panels[[2]]
  expect_equal(text$texts$text, c("sea", "land", "land"))
  expect_equal(text$texts$color, c("#01665e", "#8c510a", "#8c510a"))
  built <- ggplot2::ggplot_build(row_panel_plot(text, lay, 3))
  labels <- Filter(function(d) "label" %in% names(d), built$data)[[1]]
  expect_equal(labels$colour, c("#01665e", "#8c510a", "#8c510a"))
  points <- ggplot2::ggplot_build(row_panel_plot(point, lay, 3))
  expect_true(any(vapply(points$data, function(d) nrow(d) == 3 &&
                           "size" %in% names(d), logical(1))))
})

test_that("a features panel over positions carries a position axis", {
  gff <- paste(
    "##gff-version 3",
    "human\tdemo\tgene\t1\t3000\t.\t+\t.\tName=genA",
    "mouse\tdemo\tgene\t500\t2500\t.\t-\t.\tName=genB",
    sep = "\n"
  )
  lay <- msaview_layout(msaview(msa = msa, gff = gff) +
    geom_msa_features(coordinates = "sequence", width = 200))
  axis <- lay$row_panels[[1]]$axis
  expect_equal(axis$label[1], "0")
  expect_match(axis$label[length(axis$label)], "kb$")
  expect_lte(max(axis$at), 200)
})

test_that("node points take their support's color, and tips their label", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  w <- msaview(msa = msa, tree = "((fish:1,mouse:1)87:1,human:2)40;") +
    geom_msa_rowdata(rows) +
    geom_msa_nodepoint(type = "threshold", domain = 80,
                       range = c("#d7191c", "#1a9641"), title = "bootstrap") +
    geom_msa_tiplab("strain")
  lay <- msaview_layout(w)
  nodes <- lay$tree$nodes
  expect_equal(lay$tree$node_title, "bootstrap")
  expect_equal(nodes$color[match(c("87", "40"), nodes$key)],
               c("#1a9641", "#d7191c"))
  expect_equal(lay$rows$label, c("fish", "M1", "H1"))
  built <- ggplot2::ggplot_build(tree_plot(lay))
  points <- Filter(function(d) "shape" %in% names(d), built$data)[[1]]
  expect_setequal(points$fill, c("#1a9641", "#d7191c"))
  labels <- ggplot2::ggplot_build(labels_plot(lay))$data[[1]]$label
  expect_equal(labels, c("fish", "M1", "H1"))
  file <- tempfile(fileext = ".png")
  ggplot2::ggsave(file, msaview_plot(w, tracks = FALSE), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("an identity scale paints each value the color it names", {
  skip_if_not_installed("ggplot2")
  colored <- data.frame(name = c("human", "mouse", "fish"),
                        tone = c("#d7191c", "steelblue", "#d7191c"))
  w <- msaview(msa = msa) + geom_msa_rowdata(colored) +
    geom_msa_strip("tone", type = "identity", domain = "#d7191c",
                   labels = "pathogenic")
  lay <- msaview_layout(w)
  cells <- lay$row_panels[[1]]$cells
  expect_equal(cells$color, c("#d7191c", "#4682b4", "#d7191c"))
  legend <- lay$legends[[1]]
  expect_equal(legend$value, "#d7191c")
  expect_equal(legend$label, "pathogenic")
  built <- ggplot2::ggplot_build(row_panel_plot(lay$row_panels[[1]], lay, 3))
  tiles <- Filter(function(d) "fill" %in% names(d), built$data)[[1]]
  expect_equal(toupper(tiles$fill), toupper(cells$color))
})

test_that("a gap matching the reference's gap keeps its character", {
  lay <- msaview_layout(msaview(msa = msa, relative_to = "mouse"))
  letters <- letter_matrix(lay)
  matches <- reference_matches(lay, letters)
  expect_true(matches[3, 4])
  cells <- letter_cells(lay, letters, matches)
  fish <- cells[cells$y == -3, ]
  expect_equal(paste(fish$letter, collapse = ""), ".R.-..Q")
  human <- cells[cells$y == -1, ]
  expect_equal(paste(human$letter, collapse = ""), "...A...")
})

test_that("the pinned reference row draws as its letters on its cells", {
  skip_if_not_installed("ggplot2")
  lay <- msaview_layout(msaview(msa = msa, relative_to = "mouse",
                                residues = "clustal"))
  track <- Filter(function(t) t$id == "reference-row", lay$tracks)[[1]]
  expect_true(track$on)
  expect_equal(paste(track$cells$letter, collapse = ""), "MKA-NSE")
  letters <- letter_matrix(lay)
  fills <- cell_colors(lay, letters, "fill")[2, ]
  expect_equal(track$cells$fill, fills[match(track$cells$col, seq_along(fills))])
  built <- ggplot2::ggplot_build(track_plot(track, lay))
  expect_true(any(vapply(built$data, function(d)
    identical(paste(d$label, collapse = ""), "MKA-NSE"), logical(1))))
})

reads <- ">ref\nACGTTCG-ATCGGA\n>read1\nACGTTCG-ATCGGA\n>read2\nACGTTCGTTTCGGA"
calls <- data.frame(
  row = c("ref", "read1", "read2"), start = c(2, 6, 10), end = c(10, 6, 10),
  type = c("exon", "modified_base", "modified_base"),
  probability = c(NA, 94, 12)
)
modifications <- function(w) {
  w + geom_msa_mark(list(type = "modified_base"), fill = "probability",
                    type = "linear", domain_min = 0, domain_max = 100,
                    range = c("#0000ff", "#ff0000"), band = 1,
                    title = "modification %")
}

test_that("marks draw in order, each in its own colors and height", {
  skip_if_not_installed("ggplot2")
  w <- modifications(msaview(msa = reads, gff = calls, relative_to = "ref") +
    scale_residue_color("jbrowse_dna", field = "letter")) +
    geom_msa_mark(list(type = "exon"), height = 3, fill = I("#2e7d32"))
  lay <- msaview_layout(w)
  expect_true(lay$fill_cells)
  expect_length(lay$marks, 2)
  expect_equal(lay$marks[[1]]$title, "modification %")
  expect_true(lay$marks[[1]]$covers)
  expect_false(lay$marks[[1]]$bar)
  expect_false(lay$marks[[2]]$covers)
  expect_true(lay$marks[[2]]$bar)
  expect_equal(lay$domains$mark, c(1, 1, 2))
  expect_equal(lay$domains$fill[1:2], c("#f0000f", "#1f00e0"))
  expect_equal(lay$domains$fill[3], "#2e7d32")
  # the bar sits at the foot of the first row, 3 of its 16 pixels high, in
  # rows down from that row's top edge
  bar <- lay$marks[[2]]$shapes
  expect_equal(range(bar$y), c(1 - 3 / 16, 1))

  # a letter on the row-tall span contrasts against it; the bar leaves the
  # letter on its cell
  letters <- letter_matrix(lay)
  cells <- letter_cells(lay, letters, reference_matches(lay, letters))
  at <- function(row, col) cells[cells$y == -row & cells$x == col, ]
  expect_equal(at(2, 6)$color, "#ffffff")
  expect_equal(at(2, 6)$letter, ".")
  expect_equal(at(1, 3)$color, cell_colors(lay, letters, "text")[1, 3])

  built <- ggplot2::ggplot_build(alignment_plot(lay, TRUE, 3))
  polygons <- Filter(function(d) "group" %in% names(d) && "fill" %in% names(d) &&
                       !"label" %in% names(d), built$data)
  expect_length(polygons, 2)
  expect_equal(unique(polygons[[2]]$fill), "#2e7d32")
  drift <- abs(grDevices::col2rgb(unique(polygons[[1]]$fill)) -
                 grDevices::col2rgb(lay$domains$fill[1:2]))
  expect_lte(max(drift), 12)
  file <- tempfile(fileext = ".png")
  ggplot2::ggsave(file, msaview_plot(w, tracks = FALSE), width = 6, height = 2)
  expect_gt(file.size(file), 1000)
})

test_that("a row-tall mark covers its cells over the residue colors", {
  lay <- msaview_layout(modifications(
    msaview(msa = reads, gff = calls,
            residues = list(encoding = list(fill = list(field = "letter"))))

  ))
  expect_true(lay$fill_cells)
  expect_true(lay$letters_over_domains)
  expect_equal(lay$domains$covers, c(TRUE, TRUE))
  # the exon passes no mark's filter, so it is drawn nowhere in the alignment
  expect_false("exon" %in% lay$domains$label)
})

test_that("unset marks are the one overlay, and an empty list draws none", {
  gff <- "##gff-version 3\nhuman\tpfam\tdomain\t2\t4\t.\t.\t.\tName=Dom"
  overlay <- msaview_layout(msaview(msa = msa, gff = gff))
  expect_length(overlay$marks, 1)
  expect_equal(overlay$marks[[1]]$shapes, overlay$features$shapes)
  expect_equal(overlay$domains$mark, 1)

  none <- msaview_layout(msaview(msa = msa, gff = gff, marks = list()))
  expect_length(none$marks, 0)
  expect_null(none$domains)
  expect_true(none$fill_cells)
  expect_false(none$letters_over_domains)
})

test_that("the column axis numbers the reference row's own positions", {
  skip_if_not_installed("ggplot2")
  seqs <- c(ref = paste0(strrep("ACGT", 4), "--", strrep("ACGT", 6)),
            read = substr(strrep("ACGT", 11), 1, 42))
  w <- msaview(msa = seqs, relative_to = "ref") +
    coord_msa_row("ref", start = 146993531, name = "chrX")
  lay <- msaview_layout(w)
  positions <- lay$reference_positions
  expect_equal(positions[1:3], 146993531 + 0:2)
  expect_equal(positions[17:18], c(NA_real_, NA_real_))
  expect_equal(positions[19], 146993531 + 16)

  ruler <- position_ruler(positions)
  expect_match(ruler$labels, "^146,993,5[0-9]0$")
  expect_equal(gsub(",", "", ruler$labels),
               format(positions[ruler$breaks], scientific = FALSE))
  x <- alignment_plot(lay, TRUE, 2)$scales$get_scales("x")
  expect_equal(x$get_labels(), ruler$labels)

  plain <- msaview_layout(msaview(msa = seqs, relative_to = "ref"))
  expect_null(plain$reference_positions)
})

test_that("a track named as one of the viewer's own keeps its values apart", {
  own <- function(lay) {
    Filter(function(t) t$id == "conservation", lay$tracks)[[1]]$bars$value
  }
  w <- msaview(msa = msa, relative_to = "human") +
    geom_msa_highlight(start = 1, end = 2, mark = "bracket", label = "a")
  mine <- w + geom_msa_track(c(1, 0, 0, 0, 0, 0, 0), name = "Conservation") +
    geom_msa_track(c(0, 0, 0, 0, 0, 0, 1), name = "Conservation")
  lay <- msaview_layout(mine)
  bars <- lapply(lay$tracks, function(t) t$bars$value)
  names(bars) <- vapply(lay$tracks, function(t) t$id, "")
  expect_equal(bars[["conservation-2"]], c(1, 0, 0, 0, 0, 0, 0))
  expect_equal(bars[["conservation-3"]], c(0, 0, 0, 0, 0, 0, 1))
  expect_equal(own(lay), own(msaview_layout(w)))
  # each track the viewer adds itself has its id reserved
  added <- vapply(msaview_layout(w)$tracks, function(t) t$id, "")
  expect_contains(added, c("reference-row", "highlight-brackets"))
  expect_in(added, viewer_track_ids)
})

test_that("a figure's time grows in step with its rows", {
  skip_on_cran()
  figure <- function(n) {
    names <- sprintf("row%04d", seq_len(n))
    w <- msaview(
      msa = stats::setNames(rep("MKAANSE", n), names),
      tree = paste0("(", paste0(names, ":1", collapse = ","), ");"),
      row_data = data.frame(row = names, group = "a", size = seq_len(n))
    ) + geom_msa_strip("group") + geom_msa_bar("size")
    system.time(msaview_layout(w))[["user.self"]]
  }
  figure(10)
  # eight times the rows: about 8 times the work, where reading each model
  # getter once per row took about 50
  expect_lt(figure(1200) / max(figure(150), 0.05), 25)
})
