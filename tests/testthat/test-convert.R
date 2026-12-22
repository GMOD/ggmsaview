test_that("convert_msa handles NULL", {
  expect_null(ggmsaview:::convert_msa(NULL))
})

test_that("convert_msa handles inline FASTA string", {
  fasta <- ">s1\nACGT\n>s2\nACGA"
  expect_equal(ggmsaview:::convert_msa(fasta), fasta)
})

test_that("convert_msa handles named character vector", {
  seqs <- c(s1 = "ACGT", s2 = "ACGA")
  result <- ggmsaview:::convert_msa(seqs)
  expect_match(result, "^>s1\nACGT\n>s2\nACGA$")
})

test_that("convert_msa handles a one-sequence named vector", {
  # names are what mark a vector as sequences; a length-1 named vector used to
  # fall through to the scalar branch and be passed on as raw alignment text
  expect_equal(ggmsaview:::convert_msa(c(only = "ACGT")), ">only\nACGT")
})

test_that("convert_msa reads file", {
  tmp <- tempfile(fileext = ".fa")
  writeLines(c(">s1", "ACGT", ">s2", "ACGA"), tmp)
  result <- ggmsaview:::convert_msa(tmp)
  expect_match(result, ">s1")
  expect_match(result, "ACGT")
  unlink(tmp)
})

test_that("convert_msa errors on unsupported type", {
  expect_error(ggmsaview:::convert_msa(42), "Unsupported MSA input type")
})

test_that("convert_tree handles NULL", {
  expect_null(ggmsaview:::convert_tree(NULL))
})

test_that("convert_tree handles Newick string", {
  nwk <- "((A:0.1,B:0.2):0.3,C:0.4);"
  expect_equal(ggmsaview:::convert_tree(nwk), nwk)
})

test_that("convert_tree reads file", {
  tmp <- tempfile(fileext = ".nwk")
  writeLines("((A:0.1,B:0.2):0.3,C:0.4);", tmp)
  result <- ggmsaview:::convert_tree(tmp)
  expect_match(result, "\\(")
  unlink(tmp)
})

test_that("convert_tree handles ape phylo", {
  skip_if_not_installed("ape")
  tree <- ape::rtree(5)
  result <- ggmsaview:::convert_tree(tree)
  expect_match(result, ";$")
  for (tip in tree$tip.label) {
    expect_match(result, tip, fixed = TRUE)
  }
})

test_that("convert_tree errors on unsupported type", {
  expect_error(ggmsaview:::convert_tree(42), "Unsupported tree input type")
})

test_that("msaview creates htmlwidget", {
  w <- msaview(msa = ">s1\nACGT\n>s2\nACGA")
  expect_s3_class(w, "htmlwidget")
})

residues_json <- function(residues) {
  w <- msaview(msa = ">s1\nACGT", residues = residues)
  as.character(jsonlite::toJSON(w$x$props$residues, auto_unbox = TRUE))
}

test_that("a scheme name is the scale of the cells' fill", {
  expect_equal(residues_json("clustal"),
               '{"encoding":{"fill":{"scale":{"scheme":"clustal"}}}}')
})

test_that("a named color vector reaches the viewer as domain and range", {
  expect_equal(
    residues_json(c(K = "#1f77b4", R = "#1f77b4")),
    '{"encoding":{"fill":{"scale":{"domain":["K","R"],"range":["#1f77b4","#1f77b4"]}}}}'
  )
  expect_equal(
    residues_json(list(K = "#1f77b4")),
    '{"encoding":{"fill":{"scale":{"domain":["K"],"range":["#1f77b4"]}}}}'
  )
})

test_that("residues takes the whole part, each scale in any spelling", {
  expect_equal(
    residues_json(list(encoding = list(
      fill = list(field = "letter", scale = "clustal"),
      color = list(scale = c(K = "#1f77b4"))
    ), letters = list(show = FALSE))),
    paste0('{"encoding":{"fill":{"field":"letter","scale":{"scheme":"clustal"}},',
           '"color":{"scale":{"domain":["K"],"range":["#1f77b4"]}}},',
           '"letters":{"show":false}}')
  )
  expect_equal(residues_json(list(encoding = list(color = list()))),
               '{"encoding":{"color":{}}}')
  expect_error(residues_json(list(encoding = list(fill = list(field = "residue")))),
               "'letter' or 'feature'")
})

test_that("the 11.x residue_color lifts into residues, with a warning", {
  lifted <- function(color) {
    expect_warning(w <- msaview(msa = ">s1\nACGT", residue_color = color),
                        "residue_color is deprecated")
    as.character(jsonlite::toJSON(w$x$props$residues, auto_unbox = TRUE))
  }
  expect_equal(lifted("clustal"),
               '{"encoding":{"fill":{"scale":{"scheme":"clustal"}}}}')
  expect_equal(
    lifted(list(channel = "fill", field = "residue", scale = "clustal")),
    '{"encoding":{"fill":{"field":"letter","scale":{"scheme":"clustal"}}}}'
  )
  expect_equal(lifted(list(channel = "color", field = "residue",
                           scale = "clustal")),
               '{"encoding":{"color":{"scale":{"scheme":"clustal"}}}}')
  expect_equal(lifted(list(channel = "color")), '{"encoding":{"color":{}}}')
  expect_warning(residues_json(list(field = "feature")),
                 "residues = list(channel", fixed = TRUE)
  expect_error(
    suppressWarnings(msaview(msa = ">s1\nACGT",
                             residue_color = list(channel = "background"))),
    "residue_color's channel must be 'fill' or 'color'"
  )
})

test_that("an unnamed vector of colors is not a residue color", {
  expect_error(msaview(msa = ">s1\nACGT", residues = c("red", "blue")),
               "named vector of colors")
})

test_that("the retired tree arguments write branches and rows, with a warning", {
  expect_warning(w <- msaview(msa = ">s1\nACGT", show_branch_len = FALSE),
                      "branches$lengths", fixed = TRUE)
  expect_false(w$x$props$branches$lengths)
  expect_warning(w <- msaview(msa = ">s1\nACGT", draw_tree = FALSE),
                      "branches$show", fixed = TRUE)
  expect_false(w$x$props$branches$show)
  expect_warning(w <- msaview(msa = ">s1\nACGT", tree_order = "input"),
                      "rows$tree$order", fixed = TRUE)
  expect_equal(w$x$props$rows$tree$order, "input")
  expect_warning(w <- msaview(msa = ">s1\nACGT", tree_root = "midpoint"),
                      "rows$tree$root", fixed = TRUE)
  expect_equal(w$x$props$rows$tree$root, "midpoint")
  explicit <- suppressWarnings(msaview(
    msa = ">s1\nACGT", branches = list(lengths = TRUE), show_branch_len = FALSE
  ))
  expect_true(explicit$x$props$branches$lengths)
})
test_that("msaview with named vector + ape tree", {
  skip_if_not_installed("ape")
  tree <- ape::rtree(3)
  seqs <- setNames(c("ACGT", "ACGA", "ACGC"), tree$tip.label)
  w <- msaview(msa = seqs, tree = tree)
  expect_s3_class(w, "htmlwidget")
  expect_match(w$x$props$msa, tree$tip.label[1], fixed = TRUE)
  expect_match(w$x$props$tree, ";$")
})

test_that("convert_gff handles NULL", {
  expect_null(ggmsaview:::convert_gff(NULL))
})

test_that("convert_gff passes GFF3 text through", {
  gff <- "##gff-version 3\ns1\t.\tprotein_match\t1\t20\t.\t.\t.\tName=X"
  expect_equal(ggmsaview:::convert_gff(gff), gff)
})

test_that("convert_gff reads file", {
  tmp <- tempfile(fileext = ".gff")
  writeLines(c("##gff-version 3", "s1\t.\tprotein_match\t1\t20\t.\t.\t.\tName=X"), tmp)
  expect_match(ggmsaview:::convert_gff(tmp), "Name=X")
  unlink(tmp)
})

test_that("a features data frame becomes one object per row", {
  df <- data.frame(
    seqname = c("s1", "s1", "s2"),
    start = c(1, 50, 10),
    end = c(20, 80, 30),
    name = c("Kinase", "Zinc finger", "SH3"),
    stringsAsFactors = FALSE
  )
  features <- ggmsaview:::convert_features(df)

  expect_length(features, 3)
  expect_equal(features[[2]], list(row = "s1", start = 50, end = 80,
                                   name = "Zinc finger"))
  expect_equal(features[[3]]$row, "s2")
})

test_that("every other column travels as a field, and NA leaves it out", {
  df <- data.frame(row = c("s1", "s2"), start = 1, end = 20,
                   color = c("#c0392b", NA), group = factor(c("a", "b")),
                   stringsAsFactors = FALSE)
  features <- ggmsaview:::convert_features(df)
  expect_equal(features[[1]]$color, "#c0392b")
  expect_false("color" %in% names(features[[2]]))
  expect_equal(features[[2]]$group, "b")
})

test_that("a strand other than + or - draws no arrow", {
  df <- data.frame(row = "s1", start = 1:3, end = 5:7,
                   strand = c("+", "*", "."), feature = "gene",
                   stringsAsFactors = FALSE)
  features <- ggmsaview:::convert_features(df)
  expect_equal(features[[1]]$strand, "+")
  expect_false("strand" %in% names(features[[2]]))
  expect_false("strand" %in% names(features[[3]]))
  expect_equal(features[[1]]$type, "gene")
})

test_that("a features data frame needs its placement columns", {
  expect_error(ggmsaview:::convert_features(data.frame(start = 1, end = 2)),
               "row")
  expect_error(ggmsaview:::convert_features(data.frame(row = "s1")), "start")
})

test_that("a gff data frame reaches the viewer as features, not GFF text", {
  df <- data.frame(seqname = "s1", start = 1, end = 4, name = "Dom",
                   stringsAsFactors = FALSE)
  w <- msaview(msa = ">s1\nACGT", gff = df)
  expect_false("gff" %in% names(w$x$props))
  expect_equal(w$x$props$features[[1]]$name, "Dom")
  expect_match(
    as.character(htmlwidgets:::toJSON(w$x$props$features)),
    '[{"row":"s1","start":1,"end":4,"name":"Dom"}]', fixed = TRUE
  )
})

test_that("GFF text reaches the viewer as gff", {
  gff <- "##gff-version 3\ns1\t.\tprotein_match\t1\t4\t.\t.\t.\tName=Dom"
  w <- msaview(msa = ">s1\nACGT", gff = gff)
  expect_match(w$x$props$gff, "Name=Dom")
  expect_false("features" %in% names(w$x$props))
})

test_that("an absent gff is absent from the props, not null", {
  # a NULL list element serializes as JSON null, which the viewer's model
  # rejects as a value for an optional string
  w <- msaview(msa = ">s1\nACGT")
  expect_false("gff" %in% names(w$x$props))
  expect_false("residues" %in% names(w$x$props))
  expect_false("branches" %in% names(w$x$props))
  expect_false("hideHeader" %in% names(w$x$props))
})

test_that("msaview passes hide_header to the props", {
  w <- msaview(msa = ">s1\nACGT", hide_header = TRUE)
  expect_true(w$x$props$hideHeader)
})

test_that("convert_msa joins the lines of a document", {
  lines <- c(">s1", "ACGT", ">s2", "ACGA")
  expect_equal(ggmsaview:::convert_msa(lines), paste(lines, collapse = "\n"))
  expect_equal(ggmsaview:::convert_tree(c("((A,B),", "C);")), "((A,B),\nC);")
})

test_that("to_fasta keeps duplicate names apart and fills blank ones", {
  expect_equal(ggmsaview:::to_fasta(c(a = "X", a = "Y")), ">a\nX\n>a\nY")
  expect_equal(ggmsaview:::to_fasta(c(a = "X", "Y")), ">a\nX\n>seq2\nY")
  expect_equal(ggmsaview:::to_fasta(c("X", "Y")), ">seq1\nX\n>seq2\nY")
})

test_that("a path to a file that does not exist warns, then passes as text", {
  expect_warning(ggmsaview:::convert_msa("no_such_alignment.fa"), "no such file")
  expect_warning(ggmsaview:::convert_tree("missing/tree.nwk"), "no such file")
  # documents are never mistaken for paths
  expect_no_warning(ggmsaview:::convert_msa(">s1\nACGT"))
  expect_no_warning(ggmsaview:::convert_tree("((A,B),C);"))
  expect_no_warning(ggmsaview:::convert_msa("ACGT"))
})

test_that("convert_msa handles Biostrings string sets", {
  skip_if_not_installed("Biostrings")
  aa <- Biostrings::AAStringSet(c(human = "MVLS", mouse = "MVLT"))
  expect_equal(ggmsaview:::convert_msa(aa), ">human\nMVLS\n>mouse\nMVLT")

  unnamed <- Biostrings::DNAStringSet(c("ACGT", "ACGA"))
  expect_equal(ggmsaview:::convert_msa(unnamed), ">seq1\nACGT\n>seq2\nACGA")
})

test_that("convert_msa handles Biostrings multiple alignments", {
  skip_if_not_installed("Biostrings")
  aln <- Biostrings::DNAMultipleAlignment(c(a = "AC-T", b = "ACGT"))
  expect_equal(ggmsaview:::convert_msa(aln), ">a\nAC-T\n>b\nACGT")
})

test_that("a feature keeps large coordinates as numbers", {
  features <- ggmsaview:::convert_features(
    data.frame(row = "s1", start = 100000, end = 1234567)
  )
  expect_match(as.character(htmlwidgets:::toJSON(features)),
               '"start":100000,"end":1234567', fixed = TRUE)
})

test_that("convert_column_tracks handles NULL", {
  expect_null(ggmsaview:::convert_column_tracks(NULL))
})

test_that("convert_column_tracks keeps a one-column values vector an array", {
  tracks <- ggmsaview:::convert_column_tracks(list(
    list(id = "t", name = "T", mark = "bar", values = 0.5)
  ))
  json <- jsonlite::toJSON(tracks, auto_unbox = TRUE)
  expect_match(as.character(json), '"values":[0.5]', fixed = TRUE)
})

test_that("convert_column_tracks keeps a one-letter scale an array", {
  tracks <- ggmsaview:::convert_column_tracks(list(
    list(id = "f", name = "F", mark = "text", values = "12",
         encoding = list(color = list(scale = list(domain = "1",
                                                   range = "#aaa"))))
  ))
  json <- as.character(jsonlite::toJSON(tracks, auto_unbox = TRUE))
  expect_match(json, '"values":"12"', fixed = TRUE)
  expect_match(
    json, '"encoding":{"color":{"scale":{"domain":["1"],"range":["#aaa"]}}}',
    fixed = TRUE
  )
})

test_that("convert_column_tracks takes arcs as a data frame", {
  tracks <- ggmsaview:::convert_column_tracks(list(
    list(id = "s", name = "S", mark = "link", row = "Human",
         arcs = data.frame(start = c(31, 43), end = c(96, 109)))
  ))
  json <- as.character(jsonlite::toJSON(tracks, auto_unbox = TRUE))
  expect_match(json, '"arcs":[{"start":31,"end":96},{"start":43,"end":109}]',
               fixed = TRUE)
})

test_that("convert_column_tracks keeps a single arc an array", {
  tracks <- ggmsaview:::convert_column_tracks(list(
    list(id = "s", name = "S", mark = "link",
         arcs = list(list(start = 1, end = 10, color = "#b8860b")))
  ))
  json <- as.character(jsonlite::toJSON(tracks, auto_unbox = TRUE))
  expect_match(json, '"arcs":[{"start":1,"end":10,"color":"#b8860b"}]',
               fixed = TRUE)
})

test_that("an arc's value travels, and an NA leaves its field out", {
  tracks <- ggmsaview:::convert_column_tracks(list(
    list(id = "s", name = "S", mark = "link",
         arcs = data.frame(start = c(1, 2), end = c(5, 6), value = c(0.9, NA),
                           color = c(NA, "#b8860b")))
  ))
  json <- as.character(jsonlite::toJSON(tracks, auto_unbox = TRUE))
  expect_match(
    json,
    '"arcs":[{"start":1,"end":5,"value":0.9},{"start":2,"end":6,"color":"#b8860b"}]',
    fixed = TRUE
  )
})

test_that("a bar track's height scale takes linear or log", {
  expect_error(
    ggmsaview:::convert_column_tracks(list(
      list(id = "t", name = "T", mark = "bar", values = 1,
           encoding = list(y = list(scale = list(type = "threshold"))))
    )),
    "'linear' or 'log'"
  )
})

test_that("convert_column_tracks rejects an arc without an end", {
  expect_error(
    ggmsaview:::convert_column_tracks(list(
      list(id = "s", name = "S", mark = "link", arcs = list(list(start = 1)))
    )),
    "missing 'end'"
  )
})

test_that("convert_column_tracks rejects an unknown mark", {
  expect_error(
    ggmsaview:::convert_column_tracks(list(
      list(id = "t", name = "T", mark = "line")
    )),
    "must be 'bar' or 'rect' or 'text' or 'link' or 'features'"
  )
})

test_that("convert_column_tracks rejects a track without a mark", {
  expect_error(
    ggmsaview:::convert_column_tracks(list(list(id = "t", name = "T"))),
    "missing 'mark'"
  )
})

test_that("an 11.x column track lifts into the 12.0 spelling, with warnings", {
  tracks <- suppressWarnings(ggmsaview:::convert_column_tracks(list(
    list(id = "s", name = "S", kind = "strip", values = c(1, 2)),
    list(id = "a", name = "A", kind = "arc",
         arcs = list(list(start = 1, end = 2))),
    list(id = "f", name = "F", kind = "text", data = "12"),
    list(id = "g", name = "G", kind = "features", position = "identity",
         features = list(list(start = 1, end = 2, type = "helix")),
         encoding = list(fill = list(field = "type")))
  )))
  expect_equal(vapply(tracks, function(t) t$mark, ""),
               c("rect", "link", "text", "features"))
  expect_equal(tracks[[3]]$values, "12")
  expect_null(tracks[[3]]$data)
  expect_equal(tracks[[4]]$position, "pile")
  expect_equal(tracks[[4]]$encoding$color$field, "type")
  expect_warning(
    ggmsaview:::convert_column_tracks(list(list(id = "t", name = "T",
                                                kind = "bar", values = 1))),
    "kind is deprecated"
  )
})

test_that("a bare color is shorthand for the track's one color", {
  tracks <- ggmsaview:::convert_column_tracks(list(
    list(id = "t", name = "T", mark = "bar", values = 1, color = "#4e79a7"),
    list(id = "u", name = "U", mark = "bar", values = 1, color = "#4e79a7",
         encoding = list(color = list(value = "#e15759")))
  ))
  expect_equal(tracks[[1]]$encoding$color, list(value = "#4e79a7"))
  expect_null(tracks[[1]]$color)
  expect_equal(tracks[[2]]$encoding$color, list(value = "#e15759"))
})
test_that("convert_highlights drops list names", {
  # Map() over a named vector names its result, a named list serializes as a
  # JSON object, and the viewer iterates the array it expects
  highlights <- Map(
    function(residue, label) {
      list(row = "Ref", start = residue, end = residue, label = label)
    },
    c(His57 = 42, Ser195 = 180), c("His57", "Ser195")
  )
  json <- as.character(jsonlite::toJSON(
    ggmsaview:::convert_highlights(highlights),
    auto_unbox = TRUE
  ))
  expect_true(startsWith(json, '[{"row":"Ref"'))
})

test_that("convert_column_tracks drops list names", {
  tracks <- list(
    entropy = list(id = "e", name = "E", mark = "bar", values = c(1, 2))
  )
  json <- as.character(jsonlite::toJSON(
    ggmsaview:::convert_column_tracks(tracks),
    auto_unbox = TRUE
  ))
  expect_true(startsWith(json, '[{"id":"e"'))
})

test_that("convert_residue_mappings drops list names", {
  mappings <- list(
    src = list(row = "SRC", structure = "2SRC", segments = list(c(1, 84, 1)))
  )
  json <- as.character(jsonlite::toJSON(
    ggmsaview:::convert_residue_mappings(mappings),
    auto_unbox = TRUE
  ))
  expect_true(startsWith(json, '[{"row":"SRC"'))
})

test_that("a features column track takes its spans as a list of lists", {
  tracks <- ggmsaview:::convert_column_tracks(list(list(
    id = "ss", name = "SS", mark = "features",
    features = list(list(start = 1, end = 4, type = "helix")),
    encoding = list(color = list(field = "type", scale = list(domain = "helix",
                                                              range = "#e15759")),
                    text = list(field = "type"))
  )))
  json <- as.character(ggmsaview:::props_json(tracks))
  expect_match(json, '"features":[{"start":1,"end":4,"type":"helix"}]',
               fixed = TRUE)
  expect_match(json, '"scale":{"domain":["helix"],"range":["#e15759"]}',
               fixed = TRUE)
  expect_match(json, '"text":{"field":"type"}', fixed = TRUE)
})

test_that("a features column track's color needs a field or a value", {
  expect_error(
    ggmsaview:::convert_column_tracks(list(list(
      id = "ss", name = "SS", mark = "features",
      features = list(list(start = 1, end = 2)),
      encoding = list(color = list(scale = list(scheme = "set1")))
    ))),
    "missing 'field'"
  )
})

test_that("raw rows keep their arrays and write open ends as null", {
  rows <- ggmsaview:::convert_rows(list(
    filter = list(list(field = "year", range = list(2010, NULL)),
                  list(field = "host", oneOf = factor("wild"))),
    sort = list("Homo sapiens", list(field = "year", order = "descending")),
    color = list(field = "host"),
    tree = list(order = "input", root = "Mouse")
  ))
  expect_equal(
    as.character(ggmsaview:::props_json(rows)),
    paste0(
      '{"filter":[{"field":"year","gte":2010},',
      '{"field":"host","oneOf":["wild"]}],',
      '"sort":["Homo_sapiens",{"field":"year","order":"descending"}],',
      '"color":{"field":"host"},',
      '"tree":{"order":"input","root":{"outgroup":["Mouse"]}}}'
    )
  )
})

test_that("raw rows and facet name their fields", {
  expect_error(ggmsaview:::convert_row_facet(list(sort = "a")),
               "needs a 'field'")
  expect_equal(ggmsaview:::convert_row_facet("host"), "host")
  expect_error(
    ggmsaview:::convert_rows(list(sort = list(list(field = "a",
                                                   order = "up")))),
    "ascending"
  )
  expect_error(ggmsaview:::convert_rows(list(group = "x")), "'filter'")
})

test_that("the 11.x row_transform lifts into rows and facet, with a warning", {
  expect_warning(w <-
    msaview(msa = ">s1\nACGT", row_transform = list(
      filter = list(list(field = "host", oneOf = "duck")),
      sort = list(list(field = "year")),
      facet = list(field = "host")
    )),
    "row_transform is deprecated"
  )
  expect_equal(w$x$props$rows$filter[[1]]$field, "host")
  expect_equal(w$x$props$rows$sort[[1]]$field, "year")
  expect_equal(w$x$props$facet$field, "host")
  expect_false("rowTransform" %in% names(w$x$props))
})

test_that("the 11.x encodings lift into the parts, the first of a channel read", {
  expect_warning(w <-
    msaview(msa = ">s1\nACGT", encodings = list(
      list(channel = "tipLabel", field = "clade", scale = list(scheme = "set1")),
      list(channel = "tipLabel", field = "host"),
      list(channel = "rowLabel", field = "strain"),
      list(channel = "rowTint", field = "host"),
      list(channel = "branch", field = "clade"),
      list(channel = "nodePoint", field = "support"),
      list(channel = "featureFill", field = "gene"),
      list(channel = "featureLabel", field = "Name")
    )),
    "encodings is deprecated"
  )
  props <- w$x$props
  expect_equal(props$labels$encoding$color$field, "clade")
  expect_equal(props$labels$encoding$text, list(field = "strain"))
  expect_equal(props$rows$color$field, "host")
  expect_equal(props$branches$encoding$color$field, "clade")
  expect_equal(props$nodes$encoding$color$field, "support")
  expect_equal(props$encoding$color$field, "gene")
  expect_equal(props$encoding$text, list(field = "Name"))
  expect_false("encodings" %in% names(props))
})

test_that("an 11.x legend's labels and missingLabel move, with warnings", {
  color <- suppressWarnings(ggmsaview:::convert_color(list(
    field = "clade", scale = list(domain = "a"),
    legend = list(title = "t", labels = "A", missingLabel = "none")
  )))
  expect_equal(as.character(color$scale$names), "A")
  expect_equal(color$legend, list(title = "t", invalid = "none"))
  expect_warning(ggmsaview:::convert_color(list(legend = list(labels = "A"))),
                 "scale$names", fixed = TRUE)
})

test_that("a raw color object keeps a domain apart from domainMax", {
  color <- ggmsaview:::convert_color(list(
    field = "year", scale = list(type = "linear", domainMax = 2015)
  ))
  expect_null(color$scale[["domain"]])
  expect_equal(color$scale$domainMax, 2015)
})

test_that("ape's and phangorn's alignments become FASTA in upper case", {
  skip_if_not_installed("ape")
  letters <- matrix(c("a", "c", "-", "a", "n", "t"), 2, byrow = TRUE,
                    dimnames = list(c("Homo sapiens", "chr1:1-3"), NULL))
  fasta <- ">Homo_sapiens\nAC-\n>chr1:1-3\nANT"
  dna <- ape::as.DNAbin(letters)
  expect_equal(convert_msa(dna), fasta)
  expect_equal(convert_msa(as.list(dna)), fasta)

  protein <- matrix(c("M", "K", "M", "-"), 2, byrow = TRUE,
                    dimnames = list(c("a", "b"), NULL))
  expect_equal(convert_msa(ape::as.AAbin(protein)), ">a\nMK\n>b\nM-")

  skip_if_not_installed("phangorn")
  # a phyDat stores each distinct column once, so a repeated one is read back
  repeated <- cbind(letters, letters)
  expect_equal(convert_msa(phangorn::phyDat(repeated, type = "DNA")),
               ">Homo_sapiens\nAC-AC-\n>chr1:1-3\nANTANT")
  expect_equal(convert_msa(phangorn::phyDat(protein, type = "AA")),
               ">a\nMK\n>b\nM-")
})

test_that("a character matrix is one sequence per row", {
  m <- matrix(c("M", "K", "M", NA), 2, byrow = TRUE)
  expect_equal(convert_msa(m), ">seq1\nMK\n>seq2\nM-")
  rownames(m) <- c("a", "b")
  expect_equal(convert_msa(m), ">a\nMK\n>b\nM-")
  expect_error(convert_msa(matrix(1:4, 2)), "Unsupported MSA input type")
})
