msa <- ">Homo sapiens\nACGTACGT\n>Mouse\nACGTACGA"

test_that("highlight columns go in on their own", {
  w <- msaview(msa = msa) + geom_msa_highlight(columns = c(3, 7))
  expect_equal(as.integer(w$x$props$highlightColumns), c(3L, 7L))
  expect_false("highlights" %in% names(w$x$props))
})

test_that("a clade carries its tip names sanitized and its count", {
  w <- msaview(msa = msa) +
    geom_msa_clade(c("Homo sapiens", "Mouse"), tips = 2, color = "#fff3c4")
  clade <- w$x$props$clades[[1]]
  expect_equal(as.character(clade$mrca), c("Homo_sapiens", "Mouse"))
  expect_equal(clade$tips, 2L)
  expect_equal(clade$mark, "highlight")
  expect_equal(clade$color, "#fff3c4")
})

test_that("a clade needs a tip count", {
  expect_error(geom_msa_clade(c("Homo sapiens", "Mouse")), "tips")
})

test_that("a clade takes the mark it is given", {
  w <- msaview(msa = msa) +
    geom_msa_clade(c("Homo sapiens", "Mouse"), tips = 2,
                   mark = "bracket", label = "rodents and us") +
    geom_msa_clade(c("Homo sapiens", "Mouse"), tips = 2, mark = "collapse")
  expect_equal(w$x$props$clades[[1]]$mark, "bracket")
  expect_equal(w$x$props$clades[[1]]$label, "rodents and us")
  expect_equal(w$x$props$clades[[2]]$mark, "collapse")
})

test_that("a structure mapping lands under residueMappings", {
  mapping <- list(
    row = "Homo sapiens",
    structure = list(id = "1TUP", kind = "experimental", asymId = "A"),
    segments = list(list(rowStart = 1, rowEnd = 4,
                         structStart = 1, structEnd = 4))
  )
  w <- msaview(msa = msa) + geom_msa_structure(list(mapping))
  expect_length(w$x$props$residueMappings, 1)
  expect_equal(w$x$props$residueMappings[[1]]$row, "Homo_sapiens")
})

test_that("a row table and a scale over it compose", {
  lineages <- data.frame(
    label = c("Homo sapiens", "Mouse"),
    clade = c("primate", "rodent")
  )
  w <- msaview(msa = msa) +
    geom_msa_rowdata(lineages) +
    scale_row_color("clade", range = "set1") +
    scale_row_color("clade", channel = "rowTint",
                    domain = "primate", range = "#e41a1c")

  expect_equal(w$x$props$rowData$Homo_sapiens$clade, "primate")
  expect_length(w$x$props$encodings, 2)
  expect_equal(w$x$props$encodings[[1]]$channel, "tipLabel")
  expect_equal(w$x$props$encodings[[1]]$scale$scheme, "set1")
  json <- as.character(jsonlite::toJSON(w$x$props$encodings[[2]],
                                        auto_unbox = TRUE))
  expect_match(json, '"scale":{"domain":["primate"],"range":["#e41a1c"]}',
               fixed = TRUE)
})

test_that("a named range colors the values it names", {
  w <- msaview(msa = msa) +
    geom_msa_strip("clade", range = c(primate = "#e41a1c", rodent = "#377eb8"))
  json <- as.character(jsonlite::toJSON(w$x$props$rowPanels[[1]],
                                        auto_unbox = TRUE))
  expect_match(
    json,
    '"scale":{"domain":["primate","rodent"],"range":["#e41a1c","#377eb8"]}',
    fixed = TRUE
  )
})

test_that("a raw record keeps its scale arrays at length one", {
  w <- msaview(
    msa = msa,
    encodings = list(list(channel = "tipLabel", field = "clade",
                          scale = list(scheme = "set1"))),
    row_panels = list(list(
      kind = "strip",
      encoding = list(fill = list(
        field = "HA", legend = list(title = "lineage"),
        scale = list(domain = "H5", range = "#e41a1c")
      ))
    ))
  )
  expect_equal(w$x$props$encodings[[1]]$scale$scheme, "set1")
  strip <- w$x$props$rowPanels[[1]]
  expect_equal(strip$encoding$fill$legend$title, "lineage")
  expect_match(as.character(jsonlite::toJSON(strip, auto_unbox = TRUE)),
               '"scale":{"domain":["H5"],"range":["#e41a1c"]}', fixed = TRUE)
})

test_that("a scale with no range or domain carries no members at all", {
  w <- msaview(msa = msa) + scale_row_color("clade")
  expect_equal(names(w$x$props$encodings[[1]]), c("channel", "field"))
})

test_that("two strips append two panels, each with its own scale", {
  w <- msaview(msa = msa) +
    geom_msa_strip("HA", range = "set1", width = 12, title = "lineage") +
    geom_msa_strip("NA", header = "NA segment", title = "segment")

  panels <- w$x$props$rowPanels
  expect_length(panels, 2)
  expect_equal(panels[[1]]$kind, "strip")
  expect_equal(panels[[1]]$encoding$fill$field, "HA")
  expect_equal(panels[[1]]$encoding$fill$scale$scheme, "set1")
  expect_equal(panels[[1]]$encoding$fill$legend$title, "lineage")
  expect_equal(panels[[1]]$width, 12)
  expect_null(panels[[2]]$encoding$fill$scale)
  expect_equal(panels[[2]]$encoding$fill$legend$title, "segment")
  expect_equal(w$x$props$rowPanels[[2]]$header, "NA segment")
})

test_that("a strip needs a field", {
  expect_error(geom_msa_strip(NULL), "field")
})

test_that("a features panel carries its channels and its align transform", {
  w <- msaview(msa = msa) +
    geom_msa_features(fill = "Name", label = "Name", range = "set1",
                      align = "genE", width = 320, header = "neighborhood")

  panel <- w$x$props$rowPanels[[1]]
  expect_equal(panel$kind, "features")
  expect_equal(panel$x, "position")
  expect_equal(panel$encoding$fill$field, "Name")
  expect_equal(panel$encoding$fill$scale$scheme, "set1")
  expect_equal(panel$encoding$text$field, "Name")
  expect_equal(panel$transform[[1]]$type, "align")
  expect_equal(panel$transform[[1]]$on, "genE")
  expect_equal(panel$width, 320)
  expect_equal(panel$header, "neighborhood")
})

test_that("a features panel with no channels carries none", {
  w <- msaview(msa = msa) + geom_msa_features(x = "column")
  panel <- w$x$props$rowPanels[[1]]
  expect_equal(panel$x, "column")
  expect_null(panel$encoding)
  expect_null(panel$transform)
})

test_that("an unknown x is refused", {
  expect_error(geom_msa_features(x = "residue"), "column")
})

test_that("an unknown row panel kind is refused", {
  expect_error(
    msaview(msa = msa, row_panels = list(list(kind = "arc", field = "HA"))),
    "features"
  )
})

test_that("an unknown channel is refused", {
  expect_error(scale_row_color("clade", channel = "tipColor"), "tipLabel")
})

test_that("the feature channels read a field of the annotations", {
  w <- msaview(msa = msa) +
    scale_row_color("gene", channel = "featureFill", range = "set1") +
    scale_row_color("Name", channel = "featureLabel")

  expect_equal(w$x$props$encodings[[1]]$channel, "featureFill")
  expect_equal(w$x$props$encodings[[1]]$scale$scheme, "set1")
  expect_equal(names(w$x$props$encodings[[2]]), c("channel", "field"))
})

test_that("the branch channel reaches the props", {
  w <- msaview(msa = msa) + scale_row_color("clade", channel = "branch")
  expect_equal(w$x$props$encodings[[1]]$channel, "branch")
})

test_that("a selection keeps one row name an array, sanitized", {
  w <- msaview(msa = msa) + geom_msa_selection(2, 5, rows = "Homo sapiens")
  expect_equal(w$x$props$selection$start, 2L)
  expect_equal(w$x$props$selection$end, 5L)
  expect_equal(as.character(w$x$props$selection$rows), "Homo_sapiens")
  expect_match(
    as.character(htmlwidgets:::toJSON(w$x$props$selection)),
    '"rows":["Homo_sapiens"]', fixed = TRUE
  )
})

test_that("a selection with no rows carries none", {
  w <- msaview(msa = msa, selection = list(start = 1, end = 3))
  expect_null(w$x$props$selection$rows)
})

test_that("a selection needs its columns", {
  expect_error(msaview(msa = msa, selection = list(rows = "Mouse")), "start")
})

test_that("the diff layer names the row to compare against", {
  w <- msaview(msa = msa) + stat_msa_diff("Homo sapiens")
  expect_equal(w$x$props$relativeTo, "Homo_sapiens")
})

# The README says every msaview() argument that carries a prop has a layer.
# This is that claim: the props the arguments build, minus the base documents,
# are the props the layers build.
test_that("every prop-carrying msaview argument has a layer", {
  layers <- list(
    geom_msa_domains("##gff-version 3"),
    geom_msa_domains(gff_url = "https://example.com/d.gff"),
    geom_msa_mark(list(type = "exon"), height = 3),
    geom_msa_highlight(start = 1, end = 2),
    geom_msa_highlight(columns = 1),
    geom_msa_clade(c("Homo sapiens", "Mouse"), tips = 2),
    geom_msa_track(c(1), name = "t"),
    geom_msa_structure(list(list(
      row = "a", structure = list(id = "1ABC"),
      segments = list(list(rowStart = 1, rowEnd = 2))
    ))),
    geom_msa_rowdata(data.frame(label = "Homo sapiens", clade = "primate")),
    geom_msa_strip("clade"),
    scale_row_color("clade", range = "set1"),
    scale_residue_color("clustal", channel = "color", field = "residue"),
    coord_msa(1, 2),
    coord_msa_row("a", 146993531, name = "chrX"),
    geom_msa_selection(1, 2, trim = TRUE),
    filter_msa_rows("clade", values = "x"),
    coord_tree(order = "ladderize", root = "midpoint"),
    stat_msa_diff("a"),
    theme_msa("dark", col_width = 1, row_height = 1, draw_tree = TRUE,
              show_branch_len = TRUE, tree_area_width = 1,
              allowed_gappyness = 1, hide_header = TRUE)
  )
  reached <- unique(unlist(lapply(layers, function(l) {
    c(names(l$set), names(l$append), names(l$into))
  })))

  from_args <- msaview(
    msa = msa, gff = "##gff-version 3", residue_color = "clustal",
    marks = list(list(kind = "features", height = 3)),
    msa_url = "https://example.com/a.fa", tree_url = "https://example.com/t.nh",
    gff_url = "https://example.com/d.gff",
    column_tracks = list(list(id = "t", name = "t", kind = "bar", values = 1)),
    show_branch_len = TRUE, tree_order = "ladderize", tree_root = "midpoint",
    highlights = list(list(start = 1, end = 2)),
    highlight_columns = 1,
    clades = list(list(mrca = c("a", "b"), tips = 2, mark = "highlight")),
    residue_mappings = list(list(
      row = "a", structure = list(id = "1ABC"),
      segments = list(list(rowStart = 1, rowEnd = 2))
    )),
    row_data = data.frame(label = "a", clade = "x"),
    encodings = list(list(channel = "tipLabel", field = "clade")),
    row_panels = list(list(kind = "strip",
                           encoding = list(fill = list(field = "clade")))),
    row_transform = list(facet = list(field = "clade")),
    relative_to = "a", row_coordinates = list(row = "a", start = 10),
    region = list(start = 1, end = 2),
    selection = list(start = 1, end = 2), trim_to_selection = TRUE,
    col_width = 1,
    row_height = 1, allowed_gappyness = 1, draw_tree = TRUE,
    tree_area_width = 1, theme = "dark", hide_header = TRUE
  )
  # msa and tree are the viewer itself, so they stay arguments
  base <- c("msa", "tree", "msaFilehandle", "treeFilehandle", "msaUrl",
            "treeUrl")
  expect_equal(setdiff(names(from_args$x$props), c(base, reached)), character(0))
})

# Each layer writing a color object takes the scale arguments
# scale_row_color() documents, and each argument reaches its member of the
# record: a layer missing one would leave a ramp or a threshold reachable only
# through msaview()'s raw lists.
test_that("every color-object layer writes every scale member", {
  scale_args <- names(formals(color_members))
  args <- list(
    range = "viridis", domain = c(1, 2), title = "t", type = "linear",
    domain_min = 0, domain_max = 9, domain_mid = 4, domain_quantile = 0.99,
    reverse = TRUE, labels = c("a", "b"), missing_label = "none"
  )
  expect_setequal(names(args), scale_args)
  spans <- data.frame(start = 1, end = 2)
  records <- list(
    scale_row_color = do.call(scale_row_color, c(list("f"), args))$
      append$encodings[[1]],
    geom_msa_strip = do.call(geom_msa_strip, c(list("f"), args))$
      append$rowPanels[[1]]$encoding$fill,
    geom_msa_features = do.call(geom_msa_features, c(list(fill = "f"), args))$
      append$rowPanels[[1]]$encoding$fill,
    geom_msa_track = do.call(geom_msa_track, c(
      list(spans, name = "t", kind = "features", fill = "f"), args
    ))$append$columnTracks[[1]]$encoding$fill,
    geom_msa_track = do.call(geom_msa_track, c(
      list(c(1, 2), name = "t", kind = "strip"), args
    ))$append$columnTracks[[1]]$encoding$color,
    geom_msa_text = do.call(geom_msa_text, c(list("f", color = "g"), args))$
      append$rowPanels[[1]]$encoding$color,
    geom_msa_nodepoint = do.call(geom_msa_nodepoint, args)$
      append$encodings[[1]],
    geom_msa_mark = do.call(geom_msa_mark, c(list(fill = "f"), args))$
      append$marks[[1]]$encoding$fill
  )
  for (i in seq_along(records)) {
    layer <- names(records)[[i]]
    record <- records[[i]]
    expect_setequal(names(record$scale), c(
      "type", "domain", "scheme", "domainMin", "domainMax", "domainMid",
      "domainQuantile", "reverse"
    ))
    expect_setequal(names(record$legend), c("title", "labels", "missingLabel"))
    expect_true(all(scale_args %in% names(formals(get(layer)))), info = layer)
  }
})

# A bar or point panel's domain_min, domain_max and domain_quantile set its
# value scale, so its color record takes every other member
test_that("a value panel writes its ends to the value scale, the rest to color", {
  args <- list(
    range = "viridis", domain = c(1, 2), title = "t", type = "linear",
    domain_min = 1, domain_max = 9, domain_mid = 4, domain_quantile = 0.99,
    reverse = TRUE, labels = c("a", "b"), missing_label = "none", log = TRUE
  )
  panels <- list(
    geom_msa_bar = do.call(geom_msa_bar, c(list("x", fill = "f"), args)),
    geom_msa_point = do.call(geom_msa_point, c(list("x", color = "f"), args))
  )
  for (layer in names(panels)) {
    encoding <- panels[[layer]]$append$rowPanels[[1]]$encoding
    expect_setequal(names(encoding$x$scale),
                    c("type", "domainMin", "domainMax", "domainQuantile"))
    expect_setequal(names(encoding$color$scale), c(
      "type", "domain", "scheme", "domainMid", "reverse"
    ))
    expect_setequal(names(encoding$color$legend),
                    c("title", "labels", "missingLabel"))
    expect_true(all(names(args) %in% names(formals(get(layer)))), info = layer)
  }
})
