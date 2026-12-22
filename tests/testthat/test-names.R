test_that("an alignment and a tree agree on a name with a space", {
  skip_if_not_installed("ape")
  phy <- ape::read.tree(text = "((a:0.1,b:0.2):0.1,c:0.3);")
  phy$tip.label <- c("Homo sapiens", "chr1:1-100", "sp|P1|X (frag), v2")
  seqs <- stats::setNames(c("ACGT", "AC-T", "ACCT"), phy$tip.label)

  fasta <- ggmsaview:::convert_msa(seqs)
  rows <- sub("^>", "", grep("^>", strsplit(fasta, "\n")[[1]], value = TRUE))

  # a FASTA id ends at the first whitespace, and every other character stays
  expect_equal(rows, c("Homo_sapiens", "chr1:1-100", "sp|P1|X_(frag),_v2"))
  expect_equal(ggmsaview:::convert_tree(phy), paste0(
    "((Homo_sapiens:0.1,'chr1:1-100':0.2):0.1,'sp|P1|X_(frag),_v2':0.3);"
  ))
})

test_that("a quote in a tip name is doubled, and a quoted tip label is read", {
  skip_if_not_installed("ape")
  phy <- ape::read.tree(text = "('chr1:1-100':1,b:1);")
  expect_equal(phy$tip.label[1], "'chr1:1-100'")
  expect_equal(ggmsaview:::convert_tree(phy), "('chr1:1-100':1,b:1);")
  expect_equal(ggmsaview:::sanitize_names(phy$tip.label), c("chr1:1-100", "b"))
  phy$tip.label[1] <- "O'Brien"
  expect_equal(ggmsaview:::convert_tree(phy), "('O''Brien':1,b:1);")
})

test_that("a node label keeps its punctuation, and support stays a number", {
  skip_if_not_installed("ape")
  phy <- ape::read.tree(text = "(((a:1,b:1):1,c:1):1,(d:1,e:1):1);")
  phy$node.label <- c("root", "Clade A (n=2), sp.", "95", NA)
  expect_equal(
    ggmsaview:::convert_tree(phy),
    "(((a:1,b:1)95:1,c:1)'Clade_A_(n=2),_sp.':1,(d:1,e:1):1)root;"
  )
  phy$node.label <- c(100, 80, 95, NA)
  expect_equal(ggmsaview:::convert_tree(phy),
               "(((a:1,b:1)95:1,c:1)80:1,(d:1,e:1):1)100;")
})

test_that("every tip keeps its own name in a tree of more than nine", {
  skip_if_not_installed("ape")
  phy <- ape::stree(12, tip.label = paste0("t:", 12:1))
  back <- ape::read.tree(text = ggmsaview:::convert_tree(phy))
  expect_equal(back$tip.label, paste0("'t:", 12:1, "'"))
})

test_that("a file's names match a tree, row data and a highlight", {
  skip_if_not_installed("ape")
  skip_if_not_installed("QuickJSR")
  for (name in c("chr1:1-100", "A(b)", "O'Brien", "a[1]", "x;y", "a,b")) {
    phy <- ape::read.tree(text = "(x:1,mouse:2);")
    phy$tip.label[1] <- name
    fields <- data.frame(row = c(name, "mouse"), group = c("a", "b"))
    fasta <- paste0(">", name, "\nMKAANSE\n>mouse\nMKA-NSE")
    for (msa in list(fasta, stats::setNames(c("MKAANSE", "MKA-NSE"),
                                            c(name, "mouse")))) {
      lay <- msaview_layout(
        msaview(msa = msa, tree = phy, row_data = fields) +
          geom_msa_strip("group") + geom_msa_highlight(rows = name)
      )
      expect_equal(lay$rows$name, c(name, "mouse"))
      expect_equal(lay$rows$seq, c("MKAANSE", "MKA-NSE"))
      expect_equal(lay$row_panels[[1]]$cells$key, c("a", "b"))
      expect_equal(lay$highlights$row, 1)
    }
  }
})

test_that("a features data frame, a highlight and a track name the same row", {
  features <- ggmsaview:::convert_features(
    data.frame(seqname = "Homo sapiens", start = 1, end = 10, name = "PF1")
  )
  expect_equal(features[[1]]$row, "Homo_sapiens")

  highlights <- ggmsaview:::convert_highlights(list(
    list(row = "Homo sapiens", start = 1, end = 2),
    list(rows = c("Mus musculus", "chr1:1-100"))
  ))
  expect_equal(highlights[[1]]$row, "Homo_sapiens")
  expect_equal(as.character(highlights[[2]]$rows), c("Mus_musculus", "chr1:1-100"))

  tracks <- ggmsaview:::convert_column_tracks(list(
    list(id = "t", name = "T", mark = "bar", values = c(1, 2), row = "Homo sapiens")
  ))
  expect_equal(tracks[[1]]$row, "Homo_sapiens")
})

test_that("a row table is keyed by the name the alignment uses", {
  from_frame <- ggmsaview:::convert_row_data(
    data.frame(label = c("Homo sapiens", "chr1:1-100"),
               clade = c("primate", "contig"))
  )
  expect_equal(names(from_frame), c("Homo_sapiens", "chr1:1-100"))
  expect_equal(from_frame$Homo_sapiens$clade, "primate")

  from_list <- ggmsaview:::convert_row_data(
    list("Homo sapiens" = list(clade = "primate"))
  )
  expect_equal(names(from_list), "Homo_sapiens")
})

test_that("a row_coordinates record names the row the alignment uses", {
  records <- ggmsaview:::convert_row_coordinates(data.frame(
    row = c("Homo sapiens", "chr1:1-100"), start = c(120, 146993531),
    name = c("P04637", NA)
  ))
  expect_equal(vapply(records, function(r) r$row, ""),
               c("Homo_sapiens", "chr1:1-100"))
  expect_equal(records[[1]]$name, "P04637")
  expect_null(records[[2]]$name)

  layer <- coord_msa_row("Homo sapiens", start = 120)
  expect_equal(layer$append$rowCoordinates[[1]]$row, "Homo_sapiens")
  passed <- msaview(row_coordinates = list(row = "Homo sapiens", start = 120))
  expect_equal(passed$x$props$rowCoordinates[[1]]$row, "Homo_sapiens")
})

test_that("a name that needs no rewriting is left alone", {
  expect_equal(ggmsaview:::sanitize_names(c("seq1", "UniProt|P1|X")),
               c("seq1", "UniProt|P1|X"))
})

test_that("a URL is passed to the viewer as a filehandle, not as text", {
  widget <- msaview(
    msa = "https://example.org/aln.fa",
    tree = "https://example.org/tree.nwk"
  )
  props <- widget$x$props
  expect_equal(props$msaFilehandle$uri, "https://example.org/aln.fa")
  expect_equal(props$msaFilehandle$locationType, "UriLocation")
  expect_equal(props$treeFilehandle$uri, "https://example.org/tree.nwk")
  expect_false("msa" %in% names(props))
  expect_false("tree" %in% names(props))
})

test_that("msa_url, tree_url and gff_url pass the URL as is", {
  props <- msaview(
    msa_url = "https://example.org/aln.fa",
    tree_url = "https://example.org/tree.nwk",
    gff_url = "https://example.org/d.gff"
  )$x$props
  expect_equal(props$msaUrl, "https://example.org/aln.fa")
  expect_equal(props$treeUrl, "https://example.org/tree.nwk")
  expect_equal(props$gffUrl, "https://example.org/d.gff")
  expect_error(msaview(msa_url = "aln.fa"), "URL")
})

test_that("a URL alignment still carries an inline tree", {
  widget <- msaview(
    msa = "https://example.org/aln.fa",
    tree = "((A:0.1,B:0.2):0.3,C:0.4);"
  )
  props <- widget$x$props
  expect_equal(props$msaFilehandle$uri, "https://example.org/aln.fa")
  expect_equal(props$tree, "((A:0.1,B:0.2):0.3,C:0.4);")
})
