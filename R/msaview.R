#' Create an interactive MSA viewer
#'
#' Renders an interactive multiple sequence alignment viewer powered by
#' react-msaview. Accepts a wide range of R and Bioconductor objects for
#' both alignments and phylogenetic trees.
#'
#' \code{msaview} replaces the whitespace in a row name with an underscore, in
#' an alignment or a tree given as an R object and wherever an argument names a
#' row, because the viewer reads a FASTA name up to its first space. Every other
#' character stays, so \code{chr1:1-100} names the same row in all of them. An
#' alignment or a tree given as a file or as text keeps the names it holds: a
#' FASTA file's \code{>Homo sapiens} is the row \code{Homo}.
#'
#' @param msa Alignment data. Can be:
#'   \itemize{
#'     \item A file path to a FASTA, Stockholm, or Clustal file
#'     \item An http(s) URL, which the viewer fetches itself
#'     \item A character string containing alignment text
#'     \item A \code{DNAStringSet} or \code{AAStringSet} (Biostrings)
#'     \item A \code{DNAMultipleAlignment} or \code{AAMultipleAlignment} (Biostrings)
#'     \item A \code{DNAbin} or \code{AAbin} (ape), or a \code{phyDat} (phangorn)
#'     \item A named character vector of aligned sequences
#'     \item A character matrix of one letter per cell, its rows named
#'   }
#' @param tree Tree data. Can be:
#'   \itemize{
#'     \item A file path to a Newick file
#'     \item An http(s) URL, which the viewer fetches itself
#'     \item A character string containing a Newick tree
#'     \item An \code{ape::phylo} object
#'     \item A \code{treeio::treedata} object
#'     \item A \code{ggtree} plot object (tree is extracted automatically)
#'   }
#' @param gff Features on the rows, such as domains or genes. Can be:
#'   \itemize{
#'     \item A file path to a GFF3 file
#'     \item An http(s) URL, which the viewer fetches itself
#'     \item A character string containing GFF3 text
#'     \item A data frame with one feature per row: \code{row} (or
#'       \code{seqname}) naming the alignment row, \code{start} and
#'       \code{end} in residues of that row, and optionally \code{name}, the
#'       key the legend and the palette group by, \code{description},
#'       \code{type}, \code{strand} (\code{"+"} or \code{"-"}, which draws
#'       an arrow) and \code{color}. Every other column is a field an
#'       encoding can read. The viewer takes the frame as its \code{features}
#'       layer.
#'   }
#' @param msa_url,tree_url,gff_url An http(s) URL the viewer fetches the
#'   alignment, the tree or the GFF from, the same as passing the URL as
#'   \code{msa}, \code{tree} or \code{gff}.
#' @param residues How the residues take their colors, the viewer's
#'   \code{residues}. A scheme name colors every residue through that
#'   scheme: \code{"maeditor"} (default), \code{"clustal"}, \code{"lesk"},
#'   \code{"cinema"}, \code{"flower"}, \code{"clustalx_protein"},
#'   \code{"jalview_taylor"}, \code{"jalview_zappo"},
#'   \code{"jalview_hydrophobicity"}, \code{"jalview_buried"},
#'   \code{"jalview_prophelix"}, \code{"jalview_propstrand"},
#'   \code{"jalview_propturn"}, \code{"nucleotide"}, \code{"jbrowse_dna"},
#'   \code{"rainbow_dna"}, \code{"clustalx_dna"},
#'   \code{"clustalx_protein_dynamic"}, \code{"blosum62_dynamic"},
#'   \code{"percent_identity_dynamic"}. A named character vector or list of
#'   colors keyed by residue letter, such as
#'   \code{c(K = "#1f77b4", R = "#1f77b4")}, colors the letters it names in
#'   either case and leaves every other letter uncolored. Either is the
#'   \code{scale} of the cells' fill, in the whole part
#'   \code{list(encoding = list(fill = list(field =, scale =),
#'   color = list(scale =)), letters = list(show =))}: \code{fill} colors
#'   each cell and \code{color} each letter. A \code{fill} with
#'   \code{field = "feature"} (the default) takes the color of the feature
#'   mark covering a cell while one draws, and \code{field = "letter"} keeps
#'   the residue colors under the marks. \code{letters = list(show = FALSE)}
#'   leaves the letters out. \code{\link{scale_residue_color}} writes the
#'   same part as a layer.
#' @param marks The feature marks drawn over the alignment's cells, in drawing
#'   order, each over the features of \code{gff} its \code{filter} keeps. A
#'   list of marks, each a list with \code{mark = "features"}, and optionally
#'   \code{filter}, a list of field predicates as
#'   \code{\link{filter_msa_rows}} writes them, which a feature passes when it
#'   passes every one; \code{encoding},
#'   \code{list(color = list(field =, scale =, legend =), text = list(field =))}
#'   as a features panel takes it, or \code{color = list(value =)} for one
#'   color; \code{height}, pixels, or \code{list(band =)}, a fraction of
#'   the row height; and \code{position}, \code{"overlap"} (the default) or
#'   \code{"pile"}, which packs overlapping spans into sub-rows. A mark as tall
#'   as the row covers its cells, and a shorter one is a bar at the foot of
#'   the row. \code{NULL} (the default) draws one mark over every feature, the
#'   domain overlay, and \code{list()} draws none. \code{\link{geom_msa_mark}}
#'   adds one mark as a layer.
#' @param column_tracks Tracks supplied as data, drawn above the alignment
#'   beside the computed conservation tracks. A list of tracks, each a list
#'   with \code{id}, \code{name}, \code{mark} (\code{"bar"}, \code{"rect"},
#'   \code{"text"}, \code{"link"} or \code{"features"}), and then
#'   \code{values} (a numeric vector, one per column, drawn as bars or as a
#'   row of cells, or for a text track a string, one character per column),
#'   or \code{arcs} (pairs of positions a link joins by a curve, given as a
#'   data frame with \code{start} and \code{end} columns and an optional
#'   \code{color} and \code{value}, or a list of such lists), or for
#'   \code{mark = "features"} \code{features} (spans, as a data frame with
#'   \code{start} and \code{end} and optionally \code{strand},
#'   \code{color} and other fields, or a list of such lists), drawn as boxes
#'   or strand arrows through
#'   \code{encoding = list(color = list(field =, scale =, legend =),
#'   text = list(field =))} and \code{position} (\code{"pile"} or
#'   \code{"strandpile"}). A bar, rect, text or link track colors its own
#'   values through \code{encoding = list(color = list(scale =, legend =))},
#'   a color object with no \code{field}, or draws in one color as
#'   \code{encoding = list(color = list(value =))}. A bar's
#'   height reads its value through
#'   \code{encoding = list(y = list(scale = list(type =, domainMin =,
#'   domainMax =, domainQuantile =)))}, \code{type} \code{"linear"} (from 0
#'   to 1 by default) or \code{"log"}. Give \code{row} to index the residues
#'   of that row instead of alignment columns. \code{color} is shorthand for
#'   \code{encoding$color$value}, and \code{height} sets the pixel height.
#' @param highlights A list of labeled highlights, each a list with 1-based
#'   inclusive coordinates: \code{list(start, end)} for alignment columns,
#'   \code{list(row, start, end)} for residues of the named row, or
#'   \code{list(rows = c(...))} for whole rows, plus an optional
#'   \code{label} and \code{color}. Drawn as a bordered band (or row tint)
#'   with the label beside it.
#' @param highlight_columns Alignment columns (1-based) to highlight, as a
#'   numeric vector. The viewer draws each run of adjacent columns as one
#'   band, the way \code{highlights} draws a \code{start} and \code{end}.
#' @param clades Clades of the tree to mark, each a list with \code{mrca} (tip
#'   names whose most recent common ancestor is the clade) or \code{range}
#'   (the first and last tip of a run, in display order), \code{tips} (the
#'   number of tips the clade covers), \code{mark} (\code{"band"} or
#'   \code{"bracket"}), \code{op} (\code{"collapse"}, \code{"focus"} or
#'   \code{"rotate"}, which need \code{mrca}), and an optional \code{color}
#'   and \code{label}. A clade with neither \code{mark} nor \code{op} draws a
#'   band. A clade that resolves to a different number of tips is dropped.
#' @param residue_mappings Which residue of which structure each residue of a
#'   row is, for a viewer showing a structure beside the alignment. A list of
#'   mappings, each a list with \code{row}, \code{structure} (a list with
#'   \code{id}, \code{kind} and \code{asymId}) and \code{segments} (a list of
#'   lists with \code{rowStart}, \code{rowEnd}, \code{structStart} and
#'   \code{structEnd}), plus optional \code{accession}, \code{unobserved} and
#'   \code{rowLength}.
#' @param row_data Extra fields per alignment row, as a data frame with a
#'   \code{label} (or \code{row}) column naming the row and one column per
#'   field, the shape a ggtree \code{tibble(label = , trait = )} already has. A
#'   named list of fields per row works too.
#' @param labels The tip labels, as
#'   \code{list(show =, align =, encoding = list(color =, text =))}:
#'   \code{show = FALSE} leaves them out, \code{align} is \code{"left"} or
#'   \code{"right"}, \code{encoding$color} is a color object over a
#'   \code{row_data} field, and \code{encoding$text = list(field =)} names the
#'   field each label prints. A color object is
#'   \code{list(field =, scale =, legend =)}, or \code{list(value =)} for one
#'   color: \code{scale = list(type =, domain =, range =, scheme =,
#'   domainMin =, domainMax =, domainMid =, domainQuantile =, reverse =,
#'   names =, unknown =, invalid =)} and \code{legend = list(title =,
#'   invalid =)}, as the arguments of \code{\link{scale_row_color}} describe
#'   them. \code{\link{scale_row_color}} and \code{\link{geom_msa_tiplab}}
#'   write it as layers.
#' @param branches The tree's edges, as
#'   \code{list(show =, lengths =, encoding = list(color =))}:
#'   \code{show = FALSE} leaves the tree out and keeps a gutter for the row
#'   labels, \code{lengths = FALSE} draws a cladogram, and
#'   \code{encoding$color} colors an edge whose tips all share one value of a
#'   \code{row_data} field.
#' @param nodes The bubbles on the tree's internal nodes, as
#'   \code{list(show =, labels = list(show =), encoding = list(color =))}.
#'   \code{encoding$color} reads the field \code{support}, the Newick label
#'   after the node's closing paren.
#' @param encoding What every feature mark, features panel and features track
#'   reads where it names none, as \code{list(color =, text = list(field =))}:
#'   \code{color} a color object over a field of the features \code{gff}
#'   carries, and \code{text} the field drawn inside a span.
#' @param row_panels Panels drawn between the tree and the alignment. A list of
#'   panels, each a list with a \code{mark}. \code{mark = "rect"} fills one
#'   cell per row by a field of \code{row_data},
#'   \code{encoding = list(color = list(field =, scale =, legend =))}, which
#'   is ggtree's \code{gheatmap}. \code{mark = "features"} draws the spans the
#'   \code{gff} carries, over the alignment's columns
#'   (\code{coordinates = "alignment"}) or over each row's own residue
#'   positions (\code{coordinates = "sequence"}, the default), with
#'   \code{encoding = list(color = list(field =, scale =),
#'   text = list(field =))}, \code{transform = list(list(type = "align",
#'   on = "genE"))} and \code{position}, as a features column track takes it.
#'   \code{mark = "bar"} and \code{mark = "point"} draw a numeric
#'   \code{row_data} field along an axis,
#'   \code{encoding = list(x = list(field =, scale = list(type =,
#'   domainMin =, domainMax =, domainQuantile =)))} with \code{type}
#'   \code{"linear"} or \code{"log"}, and a point takes
#'   \code{encoding$size = list(value =)}, its diameter in pixels.
#'   \code{mark = "text"} prints a field,
#'   \code{encoding = list(text = list(field =))}. These three take an
#'   optional \code{encoding$color}, a color object over a field, which is
#'   ggtree's \code{geom_facet}. Every panel takes \code{width} in pixels
#'   and \code{name}, drawn above the column.
#' @param rows What the row axis does with the \code{row_data} fields, as a
#'   list with any of \code{filter}, a list of field predicates as
#'   \code{\link{filter_msa_rows}} writes them; \code{sort}, a list of row
#'   names that lead and \code{list(field =, order =)} keys, with
#'   \code{order} \code{"ascending"} or \code{"descending"}; \code{color}, a
#'   color object washing each row across the tree gutter and the
#'   alignment; and \code{tree = list(order =, root =)}. \code{order} is
#'   the order each node's children draw in, top to bottom:
#'   \code{"branchLength"} (the default, shortest branch first),
#'   \code{"input"} (as the tree file gives them), \code{"ladderize"}
#'   (fewest tips first) or \code{"ladderizeReverse"} (most tips first).
#'   \code{root} is \code{"midpoint"}, halfway along the longest path between
#'   two tips, or a character vector of outgroup tip names, rooting on the
#'   branch above their common ancestor. \code{\link{filter_msa_rows}},
#'   \code{\link{arrange_msa_rows}}, \code{\link{scale_row_color}} and
#'   \code{\link{coord_tree}} write it as layers.
#' @param facet Bands of rows by a \code{row_data} field, as a field name or
#'   \code{list(field =, sort =)}. \code{\link{facet_msa_rows}} writes it.
#' @param relative_to A row name. Every other row draws as its differences from
#'   that row, with matching residues as \code{.} and a gap matching its gap
#'   as the gap.
#' @param row_coordinates The coordinate system each row's residues are
#'   numbered in, as a data frame with columns \code{row}, \code{start} and
#'   optionally \code{name}, or a list of \code{list(row =, start =, name =)}:
#'   residue 1 of \code{row} is position \code{start} of the sequence
#'   \code{name}, the row's own name where absent, as for a reference row cut
#'   from chrX at 146,993,531. With a record for the \code{relative_to} row,
#'   the viewer's position ruler and \code{\link{msaview_plot}}'s column axis
#'   number that row's positions, and the tooltips print
#'   \code{chrX:146,993,540}. Every position another argument takes stays a
#'   residue of its row, counted from 1. \code{\link{coord_msa_row}} writes
#'   the same records as a layer.
#' @param region A span to zoom and scroll to once the alignment loads, as
#'   \code{list(start, end)} in alignment columns or
#'   \code{list(row, start, end)} in residues of that row, 1-based inclusive.
#' @param selection A block of the alignment to select, as
#'   \code{list(start, end)} in alignment columns, 1-based inclusive, plus an
#'   optional \code{rows}, a character vector naming the selected rows, which
#'   defaults to every row. Drawn as a blue band that a shift-drag in the
#'   viewer replaces.
#' @param trim_to_selection Logical. If \code{TRUE}, hide every column outside
#'   \code{selection}.
#' @param col_width Width of one alignment column in pixels (horizontal zoom).
#' @param row_height Height of one row in pixels (vertical zoom).
#' @param allowed_gappyness Hide columns that are at least this percent gaps.
#'   Default 100, which hides the columns holding only gaps.
#' @param tree_area_width Width of the tree and label gutter in pixels. Unset,
#'   the gutter fits the labels and the tree.
#' @param theme \code{"light"} (default), \code{"dark"}, or a list of MUI theme
#'   options merged over the JBrowse theme.
#' @param hide_header Logical. If \code{TRUE}, leave out the viewer's toolbar,
#'   for a page or Shiny app drawing its own controls.
#' @param height Widget height (CSS units or pixels).
#' @param width Widget width (CSS units or pixels).
#' @param element_id HTML element ID.
#' @param residue_color,encodings,row_transform,show_branch_len,draw_tree,tree_order,tree_root
#'   Deprecated: the react-msaview 11 spellings, which warn and write
#'   \code{residues}; \code{labels}, \code{rows$color}, \code{branches},
#'   \code{nodes} and \code{encoding}; \code{rows} and \code{facet};
#'   \code{branches$lengths}; \code{branches$show}; and
#'   \code{rows$tree$order} and \code{rows$tree$root}.
#' @return An \code{htmlwidget} object.
#'
#' @examples
#' \dontrun{
#' # --- Basic usage with character strings ---
#' msaview(
#'   msa = ">seq1\nMKAA--LV\n>seq2\nMKAAGGLV\n>seq3\nMRAA--LI",
#'   tree = "((seq1:0.1,seq2:0.2):0.3,seq3:0.4);"
#' )
#'
#' # --- From files ---
#' msaview(msa = "alignment.stock")
#' msaview(msa = "alignment.fa", tree = "tree.nwk")
#'
#' # --- From a URL, fetched by the viewer ---
#' msaview(msa = "https://gmod.org/JBrowseMSA/data/pfam.stock")
#'
#' # --- With ape ---
#' library(ape)
#' tree <- rtree(10)
#' seqs <- setNames(
#'   replicate(10, paste0(sample(c("A","C","G","T"), 100, TRUE), collapse = "")),
#'   tree$tip.label
#' )
#' msaview(msa = seqs, tree = tree)
#'
#' # --- With Biostrings ---
#' library(Biostrings)
#' dna <- readDNAStringSet("aligned.fasta")
#' msaview(msa = dna, residues = "nucleotide")
#'
#' aa <- readAAStringSet("proteins.fasta")
#' msaview(msa = aa, residues = "clustal")
#'
#' # --- With Biostrings MultipleAlignment ---
#' library(Biostrings)
#' aln <- readDNAMultipleAlignment("alignment.phy", format = "phylip")
#' msaview(msa = aln)
#'
#' # --- With ggtree (tree extracted automatically) ---
#' library(ggtree)
#' library(ape)
#' tree <- rtree(20)
#' p <- ggtree(tree) + geom_tiplab()
#'
#' # Pass the ggtree plot object directly as the tree
#' seqs <- setNames(
#'   replicate(20, paste0(sample(c("A","C","G","T"), 200, TRUE), collapse = "")),
#'   tree$tip.label
#' )
#' msaview(msa = seqs, tree = p)
#'
#' # --- With treeio ---
#' library(treeio)
#' beast_tree <- read.beast("beast_output.tree")
#' msaview(tree = beast_tree)
#'
#' # --- With the msa package ---
#' library(msa)
#' library(Biostrings)
#' seqs <- readAAStringSet("unaligned_proteins.fasta")
#' aligned <- msa(seqs, method = "ClustalOmega")
#' msaview(msa = as(aligned, "AAStringSet"))
#'
#' # --- A track from your own numbers ---
#' msaview(
#'   msa = seqs,
#'   column_tracks = list(
#'     list(id = "dnds", name = "dN/dS", mark = "bar",
#'          values = dnds,
#'          encoding = list(y = list(scale = list(domainMax = 2))),
#'          row = names(seqs)[1])
#'   )
#' )
#'
#' # --- Labeled highlights ---
#' msaview(
#'   msa = "alignment.fa",
#'   highlights = list(
#'     list(row = "human", start = 248, end = 248, label = "R248Q"),
#'     list(rows = c("beluga", "dolphin"), label = "frameshift carriers")
#'   )
#' )
#'
#' # --- Residue colors ---
#' msaview(msa = "alignment.fa", residues = "clustalx_protein_dynamic")
#' msaview(msa = "alignment.fa", residues = "percent_identity_dynamic")
#' msaview(msa = "alignment.fa",
#'         residues = c(K = "#1f77b4", R = "#1f77b4", D = "#d62728"))
#' msaview(msa = "alignment.fa", gff = "domains.gff",
#'         residues = list(encoding = list(
#'           color = list(scale = list(scheme = "clustal"))
#'         )))
#'
#' # --- In Shiny ---
#' # input$<output id>_click holds the clicked cell,
#' # input$<output id>_viewport the columns on screen, and
#' # input$<output id>_selection the block a shift-drag selects
#' library(shiny)
#' ui <- fluidPage(msaviewOutput("msa", height = "600px"), verbatimTextOutput("cell"))
#' server <- function(input, output) {
#'   output$msa <- renderMsaview({
#'     msaview(msa = "alignment.stock")
#'   })
#'   output$cell <- renderPrint(input$msa_click)
#' }
#' shinyApp(ui, server)
#' }
#'
#' @export
msaview <- function(msa = NULL, tree = NULL, gff = NULL,
                    msa_url = NULL, tree_url = NULL, gff_url = NULL,
                    residues = NULL, marks = NULL,
                    column_tracks = NULL,
                    highlights = NULL, highlight_columns = NULL,
                    clades = NULL,
                    residue_mappings = NULL, row_data = NULL,
                    labels = NULL, branches = NULL, nodes = NULL,
                    encoding = NULL, row_panels = NULL,
                    rows = NULL, facet = NULL, relative_to = NULL,
                    row_coordinates = NULL,
                    region = NULL, selection = NULL, trim_to_selection = NULL,
                    col_width = NULL, row_height = NULL,
                    allowed_gappyness = NULL,
                    tree_area_width = NULL,
                    theme = NULL, hide_header = NULL,
                    height = NULL, width = NULL, element_id = NULL,
                    residue_color = NULL, encodings = NULL,
                    row_transform = NULL, show_branch_len = NULL,
                    draw_tree = NULL, tree_order = NULL, tree_root = NULL) {
  # the viewer fetches a URL itself; passed on as document text, a URL draws a
  # one-row alignment named after it
  msa_text <- if (is_url(msa)) NULL else convert_msa(msa)
  tree_text <- if (is_url(tree)) NULL else convert_tree(tree)
  gff_text <- if (is_url(gff) || is.data.frame(gff)) NULL else convert_gff(gff)

  warn_dropped_rows(msa_text, tree_text)

  # MSAViewer props; a NULL assigned with $<- drops the field, where a NULL in
  # list() would serialize as JSON null
  props <- list()
  props$msa <- msa_text
  props$tree <- tree_text
  props$gff <- gff_text
  props$msaFilehandle <- uri_location(msa)
  props$treeFilehandle <- uri_location(tree)
  props$gffFilehandle <- uri_location(gff)
  props$msaUrl <- check_url(msa_url)
  props$treeUrl <- check_url(tree_url)
  props$gffUrl <- check_url(gff_url)
  props$features <- convert_features(gff)
  props$residues <- convert_residues(
    residues %||% deprecated_arg(residue_color, "residue_color", "residues"),
    retired = is.null(residues)
  )
  props$marks <- convert_marks(marks)
  props$columnTracks <- convert_column_tracks(column_tracks)
  props$highlights <- convert_highlights(highlights)
  props$highlightColumns <- convert_highlight_columns(highlight_columns)
  props$clades <- convert_clades(clades)
  props$residueMappings <- convert_residue_mappings(residue_mappings)
  props$rowData <- convert_row_data(row_data)
  props$labels <- convert_labels(labels)
  props$branches <- convert_branches(branches)
  props$nodes <- convert_nodes(nodes)
  props$encoding <- convert_feature_encoding(encoding)
  props$rowPanels <- convert_row_panels(row_panels)
  props$rows <- convert_rows(rows)
  props$facet <- convert_row_facet(facet)
  props$relativeTo <- sanitize_names_or_null(relative_to)
  props$rowCoordinates <- convert_row_coordinates(row_coordinates)
  props$region <- convert_region(region)
  props$selection <- convert_selection(selection)
  props$trimToSelection <- trim_to_selection
  props$colWidth <- col_width
  props$rowHeight <- row_height
  props$allowedGappyness <- allowed_gappyness
  props$treeAreaWidth <- tree_area_width
  props$theme <- theme
  props$hideHeader <- hide_header
  props <- Reduce(
    function(p, edit) set_in(p, edit$path, edit$value, replace = FALSE),
    c(
      encodings_edits(encodings),
      row_transform_edits(row_transform),
      retired_edit(show_branch_len, "show_branch_len", c("branches", "lengths")),
      retired_edit(draw_tree, "draw_tree", c("branches", "show")),
      retired_edit(check_tree_order(tree_order), "tree_order",
                   c("rows", "tree", "order")),
      retired_edit(convert_tree_root(tree_root), "tree_root",
                   c("rows", "tree", "root"))
    ),
    props
  )

  htmlwidgets::createWidget(
    name = "msaview",
    x = list(props = props),
    width = width,
    height = height,
    package = "ggmsaview",
    elementId = element_id,
    sizingPolicy = htmlwidgets::sizingPolicy(
      defaultWidth = "100%",
      defaultHeight = 550,
      viewer.fill = TRUE,
      browser.fill = TRUE,
      knitr.figure = FALSE,
      knitr.defaultWidth = "100%",
      knitr.defaultHeight = 550
    )
  )
}

#' Shiny output binding for msaview
#'
#' Use in a Shiny UI to create a placeholder for an MSA viewer.
#'
#' @param output_id Output variable name.
#' @param width CSS width (default \code{"100\%"}).
#' @param height CSS height (default \code{"550px"}).
#' @return A Shiny output element.
#' @export
msaviewOutput <- function(output_id, width = "100%", height = "550px") {
  htmlwidgets::shinyWidgetOutput(output_id, "msaview", width, height,
                                  package = "ggmsaview")
}

#' Shiny render function for msaview
#'
#' Use in a Shiny server to render an MSA viewer.
#'
#' @param expr Expression that produces an \code{msaview} widget.
#' @param env Environment.
#' @param quoted Is \code{expr} quoted?
#' @return A Shiny render function.
#' @export
renderMsaview <- function(expr, env = parent.frame(), quoted = FALSE) {
  if (!quoted) expr <- substitute(expr)
  htmlwidgets::shinyRenderWidget(expr, msaviewOutput, env, quoted = TRUE)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

need_pkg <- function(pkg, what) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("The '", pkg, "' package is required to ", what)
  }
}

# A file path, a single string of document text, or the lines of one (what
# readLines returns). Anything else is left to the caller's typed branches.
read_text <- function(x) {
  if (!is.character(x)) return(NULL)
  if (length(x) == 1 && file.exists(x)) {
    return(paste(readLines(x, warn = FALSE), collapse = "\n"))
  }
  if (length(x) == 1 && looks_like_path(x)) {
    warning("'", x, "' looks like a file path but no such file exists; ",
            "passing it to the viewer as text", call. = FALSE)
  }
  paste(x, collapse = "\n")
}

# One line ending in an extension, with none of the characters a FASTA,
# Stockholm, Newick or GFF document is made of
looks_like_path <- function(x) {
  !grepl("[\n\t>#(;]", x) && grepl("\\.[A-Za-z0-9]{1,8}$", x)
}

convert_msa <- function(msa) {
  if (is.null(msa)) return(NULL)

  if (inherits(msa, "phyDat")) {
    need_pkg("phangorn", "convert phyDat objects")
    msa <- toupper(as.character(msa))
  }
  # ape reads a base back in lower case
  if (inherits(msa, c("DNAbin", "AAbin"))) {
    need_pkg("ape", "convert DNAbin and AAbin objects")
    return(to_fasta(vapply(as.character(as.list(msa)), function(row) {
      toupper(paste(row, collapse = ""))
    }, character(1))))
  }
  if (is.character(msa) && is.matrix(msa)) {
    msa[is.na(msa)] <- "-"
    rows <- vapply(seq_len(nrow(msa)), function(i) {
      paste(msa[i, ], collapse = "")
    }, character(1))
    return(to_fasta(stats::setNames(rows, rownames(msa))))
  }

  # a named character vector holds sequences, so even a one-element named
  # vector becomes FASTA
  if (is.character(msa) && !is.null(names(msa))) {
    if (anyNA(msa)) {
      stop("the sequence of '", names(msa)[is.na(msa)][1], "' is NA")
    }
    return(to_fasta(msa))
  }
  text <- read_text(msa)
  if (!is.null(text)) return(text)

  # Biostrings XStringSet (DNAStringSet, AAStringSet, RNAStringSet)
  if (inherits(msa, "XStringSet")) {
    return(to_fasta(as.character(msa)))
  }

  # Biostrings MultipleAlignment (DNAMultipleAlignment, AAMultipleAlignment, etc.)
  if (inherits(msa, "MultipleAlignment")) {
    need_pkg("Biostrings", "convert MultipleAlignment objects")
    return(to_fasta(as.character(Biostrings::unmasked(msa))))
  }

  stop("Unsupported MSA input type: ", class(msa)[1],
       ". Expected a file path, character string, named character vector, ",
       "character matrix, XStringSet, MultipleAlignment, DNAbin, AAbin, or ",
       "phyDat.")
}

# The viewer keeps one row for each name, and draws the rows its tree has, so
# say which sequences of a FASTA alignment it leaves out
warn_dropped_rows <- function(msa_text, tree_text) {
  if (is.null(msa_text) || !grepl("^\\s*>", msa_text)) return(invisible())
  lines <- strsplit(msa_text, "\r?\n")[[1]]
  names <- sub("[[:space:]].*$", "",
               sub("^>[[:space:]]*", "", grep("^>", lines, value = TRUE)))
  # a header of ">" alone names nothing to report
  names <- names[nzchar(names)]
  repeated <- unique(names[duplicated(names)])
  if (length(repeated) > 0) {
    warning("the alignment names ", paste0("'", repeated, "'", collapse = ", "),
            " more than once, and the viewer keeps one row for each name",
            call. = FALSE)
  }
  # ape reads a quoted label otherwise than the viewer does, so a tree holding
  # one is not checked
  if (!is.null(tree_text) && !grepl("['\"]", tree_text) &&
      grepl("(", tree_text, fixed = TRUE) &&
      requireNamespace("ape", quietly = TRUE)) {
    # ape takes a line break inside a tree for part of it
    newick <- gsub("[\r\n]", "", tree_text)
    tree <- tryCatch(suppressWarnings(ape::read.tree(text = newick)),
                     error = function(e) NULL)
    if (inherits(tree, "phylo")) {
      absent <- setdiff(names, sanitize_names(tree$tip.label))
      if (length(absent) > 0) {
        warning("the tree has no tip ", paste0("'", utils::head(absent, 5), "'",
                                              collapse = ", "),
                if (length(absent) > 5) paste(" or", length(absent) - 5, "more"),
                ", so the viewer leaves out the row", call. = FALSE)
      }
    }
  }
}

# Each highlight serializes as one JSON object. `rows` has to stay an array
# even when it holds one name, and a scalar has to stay a scalar, which
# htmlwidgets' auto_unbox would otherwise decide per element. unname() keeps
# the list a JSON array: Map() over a named vector names its result, a named
# list serializes as a JSON object, and the viewer iterates the value it gets.
convert_highlights <- function(highlights) {
  if (is.null(highlights)) return(NULL)
  unname(lapply(highlights, function(h) {
    if (!is.null(h$rows)) h$rows <- I(sanitize_names(h$rows))
    if (!is.null(h$row)) h$row <- sanitize_names(h$row)
    if (!is.null(h$color)) h$color <- css_color(h$color)
    h
  }))
}

# The row table as the viewer stores it: an object keyed by row name whose
# values are that row's fields. A data frame names its rows in `key`, or in
# whichever of label/row/name it carries. The keys are row names, so they take
# the substitution the alignment and the tree take.
convert_row_data <- function(data, key = NULL) {
  if (is.null(data)) return(NULL)
  if (is.data.frame(data)) {
    key <- key %||% intersect(c("label", "row", "name"), names(data))[1]
    if (is.na(key)) {
      stop("row_data needs a 'label' or 'row' column naming each row, got ",
           paste(names(data), collapse = ", "))
    }
    # a column number picks the key as data[[key]] does
    if (is.character(key) && !key %in% names(data)) {
      stop("row_data has no '", key, "' column, got ",
           paste(names(data), collapse = ", "))
    }
    fields <- setdiff(names(data), key)
    if (length(fields) == 0) {
      stop("row_data needs a field column beside '", key, "'")
    }
    table <- lapply(seq_len(nrow(data)), function(i) {
      as.list(vapply(fields, function(f) as.character(data[[f]][[i]]),
                     character(1)))
    })
    names(table) <- sanitize_names(data[[key]])
    return(table)
  }
  if (!is.list(data) || is.null(names(data))) {
    stop("row_data must be a data frame or a named list of fields per row")
  }
  stats::setNames(lapply(data, as.list), sanitize_names(names(data)))
}

css_color_names <- strsplit(trimws("
  aliceblue antiquewhite aqua aquamarine azure beige bisque black
  blanchedalmond blue blueviolet brown burlywood cadetblue chartreuse
  chocolate coral cornflowerblue cornsilk crimson cyan darkblue darkcyan
  darkgoldenrod darkgray darkgreen darkgrey darkkhaki darkmagenta
  darkolivegreen darkorange darkorchid darkred darksalmon darkseagreen
  darkslateblue darkslategray darkslategrey darkturquoise darkviolet
  deeppink deepskyblue dimgray dimgrey dodgerblue firebrick floralwhite
  forestgreen fuchsia gainsboro ghostwhite gold goldenrod gray green
  greenyellow grey honeydew hotpink indianred indigo ivory khaki lavender
  lavenderblush lawngreen lemonchiffon lightblue lightcoral lightcyan
  lightgoldenrodyellow lightgray lightgreen lightgrey lightpink lightsalmon
  lightseagreen lightskyblue lightslategray lightslategrey lightsteelblue
  lightyellow lime limegreen linen magenta maroon mediumaquamarine
  mediumblue mediumorchid mediumpurple mediumseagreen mediumslateblue
  mediumspringgreen mediumturquoise mediumvioletred midnightblue mintcream
  mistyrose moccasin navajowhite navy oldlace olive olivedrab orange
  orangered orchid palegoldenrod palegreen paleturquoise palevioletred
  papayawhip peachpuff peru pink plum powderblue purple rebeccapurple red
  rosybrown royalblue saddlebrown salmon sandybrown seagreen seashell sienna
  silver skyblue slateblue slategray slategrey snow springgreen steelblue
  tan teal thistle tomato turquoise violet wheat white whitesmoke yellow
  yellowgreen
"), "[[:space:]]+")[[1]]

# An R color name CSS does not have, such as "gray80", as its hex, which the
# viewer would otherwise draw black. A name both have keeps the CSS color.
css_color <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  if (!is.character(x)) return(x)
  name <- tolower(x)
  r_only <- !is.na(x) & name %in% grDevices::colors() &
    !name %in% css_color_names
  if (any(r_only)) {
    x[r_only] <- grDevices::rgb(t(grDevices::col2rgb(name[r_only])),
                                maxColorValue = 255)
  }
  x
}

# A color object as JSON, `list(field, value, scale = list(type, domain,
# range, scheme, domainMin, ..., names, unknown, invalid), legend =
# list(title, invalid))`, with the scale's `domain`, `range` and `names` kept
# arrays at any length. `[[` reads `domain` exactly, where `$` would take
# `domainMax`. The 11.x `legend$labels` and `legend$missingLabel` move to
# `scale$names` and `legend$invalid`.
convert_color <- function(color, what = "a color object") {
  color <- as.list(color)
  scale <- as.list(color[["scale"]])
  legend <- lift_member(as.list(color[["legend"]]), "missingLabel", "invalid",
                        paste0(what, "'s legend"))
  if (!is.null(legend[["labels"]])) {
    deprecated(paste0(what, "'s legend$labels"), "scale$names")
    scale[["names"]] <- scale[["names"]] %||% legend[["labels"]]
    legend[["labels"]] <- NULL
  }
  check_scale_type(scale[["type"]])
  for (member in c("domain", "range", "names")) {
    if (!is.null(scale[[member]])) {
      values <- unlist(scale[[member]])
      scale[[member]] <- I(if (member == "domain") scale_domain(values)
                           else if (member == "range") css_color(as.character(values))
                           else as.character(values))
    }
  }
  for (member in c("unknown", "invalid")) {
    if (!is.null(scale[[member]])) scale[[member]] <- css_color(scale[[member]])
  }
  if (!is.null(color[["value"]])) color[["value"]] <- css_color(color[["value"]])
  color[["scale"]] <- if (length(scale) > 0) scale
  color[["legend"]] <- if (length(legend) > 0) legend
  color
}

# A color object that reads a field of the records, or holds one color as
# `value` where `constant` allows it
convert_field_color <- function(color, what, constant = FALSE) {
  color <- as.list(color)
  if (constant && !is.null(color[["value"]]) && is.null(color[["field"]])) {
    color[["value"]] <- css_color(color[["value"]])
    color
  } else if (is.null(color[["field"]])) {
    stop(what, " is missing 'field'",
         if (constant) ", the field it reads, or 'value', one color")
  } else {
    convert_color(color, what)
  }
}

# a threshold scale's cuts are numbers, and an ordinal scale's values strings
scale_domain <- function(domain) {
  if (is.numeric(domain)) domain else as.character(domain)
}

check_scale_type <- function(type) {
  types <- c("ordinal", "linear", "log", "threshold", "identity")
  if (!is.null(type) && !(length(type) == 1 && type %in% types)) {
    stop("a scale's type must be one of ",
         paste0("'", types, "'", collapse = ", "), ", got ",
         paste0("'", type, "'", collapse = ", "))
  }
}

check_value_scale_type <- function(type) {
  if (!is.null(type) && !(length(type) == 1 && type %in% c("linear", "log"))) {
    stop("a value scale's type must be 'linear' or 'log', got ",
         paste0("'", type, "'", collapse = ", "))
  }
}

# How a features track's or panel's overlapping spans share its height, the
# 11.x `identity` read as `pile`
lift_position <- function(record, what) {
  record <- lift_value(record, "position", "identity", "pile", what)
  check_one_of(record[["position"]], paste0(what, "'s position"),
               c("pile", "strandpile"))
  record
}

# The row axis: its `filter` and `sort` arrays at any length, `color` a color
# object over a row field, and `tree` the tree's order and root
convert_rows <- function(rows) {
  if (is.null(rows)) return(NULL)
  rows <- as.list(rows)
  check_members(rows, "rows", c("filter", "sort", "color", "tree"))
  drop_null(list(
    filter = if (!is.null(rows[["filter"]])) {
      unname(lapply(rows[["filter"]], convert_data_filter))
    },
    sort = if (!is.null(rows[["sort"]])) {
      unname(lapply(rows[["sort"]], convert_row_sort))
    },
    color = if (!is.null(rows[["color"]])) {
      convert_field_color(rows[["color"]], "rows$color", constant = TRUE)
    },
    tree = if (!is.null(rows[["tree"]])) convert_row_tree(rows[["tree"]])
  ))
}

convert_row_tree <- function(tree) {
  tree <- as.list(tree)
  check_members(tree, "rows$tree", c("order", "root"))
  drop_null(list(order = check_tree_order(tree[["order"]]),
                 root = convert_tree_root(tree[["root"]])))
}

check_members <- function(record, what, members) {
  if (!is.list(record) || !all(names(record) %in% members)) {
    stop(what, " must be a list with any of ",
         paste0("'", members, "'", collapse = ", "), ", got ",
         paste0("'", names(record), "'", collapse = ", "))
  }
}

# The 11.x `row_transform`'s `filter` and `sort` as the members of `rows`,
# and its `facet` as `facet`
row_transform_edits <- function(transform) {
  if (is.null(transform)) return(NULL)
  deprecated("row_transform", "rows and facet")
  transform <- as.list(transform)
  check_members(transform, "row_transform", c("filter", "sort", "facet"))
  rows <- convert_rows(transform[intersect(c("filter", "sort"),
                                           names(transform))])
  c(lapply(names(rows), function(member) {
    list(path = c("rows", member), value = rows[[member]])
  }), if (!is.null(transform$facet)) {
    list(list(path = "facet", value = convert_row_facet(transform$facet)))
  })
}

row_filter_tests <- c("equal", "oneOf", "noneOf", "lt", "lte", "gt", "gte",
                      "range", "valid")

# jbrowse-components' field predicate, as react-msaview reads it: `oneOf` and
# `noneOf` stay arrays at length one, and `range`, the R spelling of a pair of
# bounds, becomes `gte` and `lte`, an NA end leaving that bound out
convert_row_filter <- function(test, what = "a row filter") {
  test <- as.list(test)
  if (is.null(test$field)) stop(what, " needs a 'field'")
  named <- setdiff(names(test), "field")
  unknown <- setdiff(named, row_filter_tests)
  if (length(unknown) > 0) {
    stop(what, " on '", test$field, "' does not test ",
         paste(unknown, collapse = ", "), "; it takes ",
         paste(row_filter_tests, collapse = ", "))
  }
  if (length(named) == 0) {
    stop(what, " on '", test$field, "' needs a test: ",
         paste(row_filter_tests, collapse = ", "))
  }
  for (member in c("oneOf", "noneOf")) {
    if (!is.null(test[[member]])) {
      values <- unlist(test[[member]])
      test[[member]] <- I(if (is.factor(values)) as.character(values) else values)
    }
  }
  if (!is.null(test$range)) {
    ends <- vapply(as.list(test$range), function(v) {
      if (is.null(v) || is.na(v)) NA_real_ else as.numeric(v)
    }, numeric(1))
    if (length(ends) != 2) {
      stop(what, "'s range is c(min, max), with NA for an open end")
    }
    if (!is.null(test$gte) || !is.null(test$lte)) {
      stop(what, " on '", test$field, "' gives range beside gte or lte")
    }
    if (!is.na(ends[1])) test$gte <- ends[1]
    if (!is.na(ends[2])) test$lte <- ends[2]
    test$range <- NULL
    if (length(setdiff(names(test), "field")) == 0) {
      stop(what, " on '", test$field, "' has a range open at both ends")
    }
  }
  test
}

# A filter over row data. The viewer holds a data frame's logical as the text
# "TRUE" and a list's as itself, so a logical is tested both ways. A bound
# compares numbers, and the viewer leaves out one that is none.
convert_data_filter <- function(test) {
  given <- as.list(test)
  test <- convert_row_filter(test)
  if (is.logical(test$equal) && is.null(test$oneOf)) {
    test$oneOf <- I(test$equal)
    test$equal <- NULL
  }
  for (member in c("oneOf", "noneOf")) {
    values <- unclass(test[[member]])
    if (is.logical(values)) {
      values <- values[!is.na(values)]
      test[[member]] <- I(c(as.list(values), as.list(as.character(values))))
    }
  }
  dates <- FALSE
  for (bound in c("gte", "gt", "lte", "lt")) {
    value <- test[[bound]]
    number <- suppressWarnings(as.numeric(value))
    if (is.character(value) && length(value) == 1 && !is.na(number)) {
      test[[bound]] <- number
    } else if (!is.null(value) && !is.numeric(value) &&
               !inherits(value, "difftime")) {
      dates <- TRUE
    }
  }
  if (any(dates)) {
    warning("a row filter's bounds compare numbers, so the viewer does not ",
            "apply the one on '", test$field, "' as written", call. = FALSE)
  }
  test
}

# An entry of `rows.sort`: a row name that leads, or a key over a field
convert_row_sort <- function(key) {
  if (is.character(key) && length(key) == 1) return(sanitize_names(key))
  key <- as.list(key)
  if (is.null(key$field)) stop("a row sort needs a 'field'")
  check_one_of(key$order, "a row sort's order", c("ascending", "descending"))
  key
}

# `facet` as a field name, or the field and the values whose bands lead
convert_row_facet <- function(facet) {
  if (is.null(facet)) return(NULL)
  if (is.character(facet) && length(facet) == 1) return(facet)
  facet <- as.list(facet)
  if (is.null(facet$field)) stop("a row facet needs a 'field'")
  if (!is.null(facet$sort)) facet$sort <- I(as.character(unlist(facet$sort)))
  facet
}

# Where each 11.x `encodings` channel lives in a 12.0 part, and whether it is
# a text channel, which reads a field through no scale
encoding_paths <- list(
  tipLabel = c("labels", "encoding", "color"),
  rowLabel = c("labels", "encoding", "text"),
  rowTint = c("rows", "color"),
  branch = c("branches", "encoding", "color"),
  nodePoint = c("nodes", "encoding", "color"),
  featureFill = c("encoding", "color"),
  featureLabel = c("encoding", "text")
)

text_channels <- c("featureLabel", "rowLabel")

# Each 11.x `encodings` entry as an edit of the part member it moved to. A
# channel repeated is read in its first entry, as 11.x read it.
encodings_edits <- function(encodings) {
  if (is.null(encodings)) return(NULL)
  deprecated("encodings", "labels, rows$color, branches, nodes and encoding")
  if (!is.list(encodings)) {
    stop("encodings must be a list of encodings, each a list with channel and field")
  }
  unname(lapply(encodings, function(e) {
    e <- as.list(e)
    for (field in c("channel", "field")) {
      if (is.null(e[[field]])) stop("encoding is missing '", field, "'")
    }
    check_one_of(e$channel, "an encoding's channel", names(encoding_paths))
    channel <- e$channel
    e$channel <- NULL
    list(
      path = encoding_paths[[channel]],
      value = if (channel %in% text_channels) list(field = e$field)
              else convert_color(e, paste0("the ", channel, " encoding"))
    )
  }))
}

# A deprecated argument as the edit of the member it moved to
retired_edit <- function(value, arg, path) {
  if (is.null(value)) return(NULL)
  deprecated(arg, paste(path, collapse = "$"))
  list(list(path = path, value = value))
}

# A part's `encoding`, each channel a color object or a text field
convert_part_encoding <- function(encoding, what, channels) {
  encoding <- as.list(encoding)
  check_members(encoding, paste0(what, "$encoding"), channels)
  if (!is.null(encoding[["color"]])) {
    encoding[["color"]] <- convert_field_color(
      encoding[["color"]], paste0(what, "$encoding$color"), constant = TRUE
    )
  }
  if (!is.null(encoding[["text"]])) {
    encoding[["text"]] <- convert_text_channel(encoding[["text"]],
                                               paste0(what, "$encoding$text"))
  }
  encoding
}

convert_text_channel <- function(text, what) {
  text <- as.list(text)
  if (is.null(text[["field"]])) stop(what, " is missing 'field'")
  text
}

convert_part <- function(part, what, members, channels) {
  if (is.null(part)) return(NULL)
  part <- as.list(part)
  check_members(part, what, members)
  if (!is.null(part[["encoding"]])) {
    part[["encoding"]] <- convert_part_encoding(part[["encoding"]], what,
                                                channels)
  }
  part
}

convert_labels <- function(labels) {
  labels <- convert_part(labels, "labels", c("show", "align", "encoding"),
                         c("color", "text"))
  check_one_of(labels$align, "labels$align", c("left", "right"))
  labels
}

convert_branches <- function(branches) {
  convert_part(branches, "branches", c("show", "lengths", "encoding"), "color")
}

convert_nodes <- function(nodes) {
  nodes <- convert_part(nodes, "nodes", c("show", "labels", "encoding"),
                        "color")
  if (!is.null(nodes$labels)) {
    nodes$labels <- as.list(nodes$labels)
    check_members(nodes$labels, "nodes$labels", "show")
  }
  nodes
}

convert_feature_encoding <- function(encoding) {
  if (is.null(encoding)) return(NULL)
  convert_part_encoding(encoding, "the features'", c("color", "text"))
}

# Each panel serializes as one JSON object, with its width and name scalars.
# A features panel carries its channels under `encoding` and its transforms as
# an array. The 11.x spellings lift: `kind` to `mark`, `strip` to `rect`,
# `header` to `name`, `encoding.fill` to `encoding.color`, a features panel's
# `x` to `coordinates`, and a point's `size` to `encoding.size`.
convert_row_panels <- function(panels) {
  if (is.null(panels)) return(NULL)
  if (!is.list(panels)) {
    stop("row_panels must be a list of panels, each a list with mark and encoding")
  }
  unname(lapply(panels, function(panel) {
    what <- "a row panel"
    panel <- lift_mark(as.list(panel), what)
    panel$mark <- panel$mark %||% "rect"
    panel <- lift_value(panel, "mark", "strip", "rect", what)
    check_one_of(panel$mark, "a row panel's mark",
                 c("rect", "features", "bar", "point", "text"))
    panel <- lift_member(panel, "header", "name", what)
    panel$encoding <- if (!is.null(panel$encoding)) {
      lift_member(as.list(panel$encoding), "fill", "color",
                  paste0(what, "'s encoding"))
    }
    if (!is.null(panel$width)) panel$width <- as.numeric(panel$width)
    if (panel$mark %in% c("bar", "point", "text")) {
      convert_value_panel(panel)
    } else if (panel$mark == "features") {
      convert_features_panel(panel)
    } else {
      if (is.null(panel$encoding$color)) {
        stop("a rect panel is missing 'encoding$color$field'")
      }
      panel$encoding <- list(color = convert_field_color(
        panel$encoding$color, "a rect panel's color"
      ))
      panel
    }
  }))
}

coordinates_of_x <- c(column = "alignment", position = "sequence")

convert_features_panel <- function(panel) {
  what <- "a features panel"
  panel <- lift_position(panel, what)
  if (!is.null(panel$x)) {
    deprecated(paste0(what, "'s x"), "coordinates")
    check_one_of(panel$x, paste0(what, "'s x"), names(coordinates_of_x))
    panel$coordinates <- panel$coordinates %||% coordinates_of_x[[panel$x]]
    panel$x <- NULL
  }
  panel$coordinates <- panel$coordinates %||% "sequence"
  check_one_of(panel$coordinates, paste0(what, "'s coordinates"),
               c("alignment", "sequence"))
  if (!is.null(panel$encoding)) {
    panel$encoding <- convert_part_encoding(panel$encoding, what,
                                            c("color", "text"))
  }
  if (!is.null(panel$filter)) {
    panel$filter <- unname(lapply(panel$filter, convert_row_filter,
                                  what = "a features panel's filter"))
  }
  if (!is.null(panel$transform)) {
    panel$transform <- unname(lapply(panel$transform, as.list))
  }
  panel
}

# A bar or point panel reads a number through `encoding.x`, a field and its
# value scale, and a text panel prints `encoding.text`'s field; each takes an
# optional `encoding.color` over a field of its own, and a point
# `encoding.size`, its diameter in pixels
convert_value_panel <- function(panel) {
  what <- paste("a", panel$mark, "panel")
  encoding <- as.list(panel$encoding)
  channel <- if (panel$mark == "text") "text" else "x"
  read <- as.list(encoding[[channel]])
  if (is.null(read$field)) {
    stop(what, " is missing 'encoding$", channel, "$field'")
  }
  if (!is.null(read$scale)) {
    read$scale <- as.list(read$scale)
    check_value_scale_type(read$scale$type)
  }
  encoding[[channel]] <- read
  if (!is.null(encoding$color)) {
    encoding$color <- convert_field_color(encoding$color,
                                          paste0(what, "'s color"))
  }
  if (!is.null(panel$size)) {
    deprecated(paste0(what, "'s size"), "encoding$size$value")
    encoding$size <- encoding$size %||% panel$size
    panel$size <- NULL
  }
  if (!is.null(encoding$size)) {
    size <- encoding$size
    encoding$size <- list(value = as.numeric(if (is.list(size)) size$value
                                             else size))
  }
  panel$encoding <- encoding
  panel
}

clade_ops <- c("collapse", "focus", "rotate")

# Each clade serializes as one JSON object. `mrca` and `range` stay arrays at
# length one, and they hold row names, so they take the substitution the
# alignment and the tree take. The 11.x `mark: "highlight"` is a band, and
# `mark: "collapse" | "focus" | "rotate"` an `op`.
convert_clades <- function(clades) {
  if (is.null(clades)) return(NULL)
  if (!is.list(clades)) {
    stop("clades must be a list of clades, each a list with mrca or range, and tips")
  }
  unname(lapply(clades, function(clade) {
    clade <- lift_value(as.list(clade), "mark", "highlight", "band", "a clade")
    if (isTRUE(clade$mark %in% clade_ops)) {
      deprecated(paste0("a clade's mark = \"", clade$mark, "\""),
                 paste0("op = \"", clade$mark, "\""))
      clade$op <- clade$op %||% clade$mark
      clade$mark <- NULL
    }
    if (is.null(clade$mrca) && is.null(clade$range)) {
      stop("a clade needs 'mrca', the tip names it spans, or 'range', its two ends")
    }
    if (is.null(clade$tips)) {
      stop("a clade needs 'tips', the number of tips it covers")
    }
    check_one_of(clade$mark, "a clade's mark", c("band", "bracket"))
    check_one_of(clade$op, "a clade's op", clade_ops)
    if (!is.null(clade$op) && is.null(clade$mrca)) {
      stop("a clade's op needs 'mrca', the node it applies to")
    }
    if (!is.null(clade$mrca)) clade$mrca <- I(sanitize_names(clade$mrca))
    if (!is.null(clade$range)) clade$range <- I(sanitize_names(clade$range))
    clade$tips <- as.integer(clade$tips)
    if (!is.null(clade$color)) clade$color <- css_color(clade$color)
    if (is.null(clade$mark) && is.null(clade$op)) clade$mark <- "band"
    clade
  }))
}

check_tree_order <- function(order) {
  orders <- c("branchLength", "input", "ladderize", "ladderizeReverse")
  if (!is.null(order) && !(length(order) == 1 && order %in% orders)) {
    stop("tree_order must be one of ", paste(orders, collapse = ", "))
  }
  order
}

# "midpoint" goes as the string, and any other names are an outgroup, which
# stays an array at length one and takes the tree's row-name substitution
convert_tree_root <- function(root) {
  if (is.null(root)) return(NULL)
  if (identical(root, "midpoint")) return("midpoint")
  list(outgroup = I(sanitize_names(root)))
}

# One column stays a JSON array. Integers, because a column is a position and
# jsonlite writes a double as 12.0, which the viewer reads as a fractional
# column.
convert_highlight_columns <- function(columns) {
  if (is.null(columns)) return(NULL)
  I(as.integer(columns))
}

# Each mapping serializes as one JSON object, with `segments` and `unobserved`
# staying arrays at length one.
convert_residue_mappings <- function(mappings) {
  if (is.null(mappings)) return(NULL)
  if (!is.list(mappings)) {
    stop("residue_mappings must be a list of mappings, each a list with row, structure and segments")
  }
  unname(lapply(mappings, function(m) {
    for (field in c("row", "structure", "segments")) {
      if (is.null(m[[field]])) stop("residue mapping is missing '", field, "'")
    }
    m$row <- sanitize_names(m$row)
    m$segments <- I(lapply(m$segments, as.list))
    if (!is.null(m$unobserved)) {
      m$unobserved <- I(lapply(m$unobserved, function(pair) I(as.integer(pair))))
    }
    m
  }))
}

# One object, not an array, so its scalars unbox the way the viewer reads them
convert_region <- function(region) {
  if (is.null(region)) return(NULL)
  if (!is.list(region) || is.null(region$start) || is.null(region$end)) {
    stop("region must be a list with start and end, and an optional row")
  }
  region$start <- as.integer(region$start)
  region$end <- as.integer(region$end)
  if (!is.null(region$row)) region$row <- sanitize_names(region$row)
  region
}

# One object, like a region, with `rows` kept an array when it names one row
convert_selection <- function(selection) {
  if (is.null(selection)) return(NULL)
  if (!is.list(selection) || is.null(selection$start) ||
      is.null(selection$end)) {
    stop("selection must be a list with start and end, and optional rows")
  }
  selection$start <- as.integer(selection$start)
  selection$end <- as.integer(selection$end)
  if (!is.null(selection$rows)) {
    selection$rows <- I(sanitize_names(selection$rows))
  }
  selection
}

# Each mark serializes as one JSON object, its `filter` an array of tests read
# as a row filter's are, its `encoding.color` a color object or one color, and
# `mark` the type alone, or a definition naming the spans' `height`, a number
# of pixels or `{band}`
convert_marks <- function(marks) {
  if (is.null(marks)) return(NULL)
  if (!is.list(marks)) {
    stop("marks must be a list of marks, each a list with mark = \"features\"")
  }
  unname(lapply(marks, convert_mark))
}

convert_mark <- function(mark) {
  what <- "a mark"
  mark <- lift_mark(as.list(mark), what)
  definition <- if (is.list(mark$mark)) mark$mark
  type <- (if (is.list(mark$mark)) mark$mark$type else mark$mark) %||% "features"
  check_one_of(type, "a mark's mark", "features")
  if (!is.null(definition$height) && !is.null(mark$height)) {
    stop("a mark's height is given inside its mark or beside it, not both")
  }
  height <- convert_mark_height(mark$height %||% definition$height)
  mark$height <- NULL
  mark$mark <- if (is.null(height)) type else list(type = type, height = height)
  check_one_of(mark$position, "a mark's position", c("overlap", "pile"))
  if (!is.null(mark$filter)) {
    mark$filter <- unname(lapply(mark$filter, convert_row_filter,
                                 what = "a mark's filter"))
  }
  if (!is.null(mark$encoding)) {
    mark$encoding <- convert_part_encoding(
      lift_member(as.list(mark$encoding), "fill", "color",
                  paste0(what, "'s encoding")),
      what, c("color", "text")
    )
  }
  mark
}

# A record's 11.x `kind` as its `mark`
lift_mark <- function(record, what) {
  lift_member(record, "kind", "mark", what)
}

convert_mark_height <- function(height) {
  if (is.null(height)) {
    NULL
  } else if (is.list(height) && !is.null(height$band)) {
    list(band = as.numeric(height$band))
  } else if (is.numeric(height) && length(height) == 1) {
    height
  } else {
    stop("a mark's height is a number of pixels or list(band =), got ",
         deparse(height))
  }
}

# One object per record, `start` a number and `row` a row name, which takes
# the substitution the alignment and the tree take. A data frame gives one
# record per row, and an NA name leaves the record its row's own name.
convert_row_coordinates <- function(records) {
  if (is.null(records)) return(NULL)
  if (is.data.frame(records)) {
    records <- lapply(seq_len(nrow(records)), function(i) {
      drop_null(lapply(c(row = "row", start = "start", name = "name"),
                       function(field) field_of(records, i, field)))
    })
  } else if (is.list(records) && !is.null(records$row)) {
    records <- list(records)
  }
  if (!is.list(records)) {
    stop("row_coordinates must be a data frame or a list of records, each ",
         "with row and start")
  }
  unname(lapply(records, function(record) {
    record <- as.list(record)
    for (field in c("row", "start")) {
      if (is.null(record[[field]])) {
        stop("a row_coordinates record is missing '", field, "'")
      }
    }
    record$row <- sanitize_names(record$row)
    record$start <- as.numeric(record$start)
    if (!is.null(record$name)) record$name <- as.character(record$name)
    record
  }))
}

# The residues part, from itself as a list, from the 11.x `residueColor`
# object, or from the fill's scale alone: a scheme name, or a named vector or
# list of colors whose names are the domain. `retired` is set where the value
# came through `residue_color`, which has warned already.
convert_residues <- function(residues, retired = FALSE) {
  named <- is.list(residues) && length(residues) > 0 &&
    !is.null(names(residues))
  if (is.null(residues)) {
    NULL
  } else if (named && all(names(residues) %in% c("encoding", "letters"))) {
    convert_residues_part(residues)
  } else if (named && all(names(residues) %in% c("channel", "field", "scale"))) {
    if (!retired) {
      deprecated("residues = list(channel =, field =, scale =)",
                 "residues = list(encoding = list(fill =, color =))")
    }
    lift_residue_color(residues)
  } else {
    list(encoding = list(fill = list(scale = convert_residue_scale(residues))))
  }
}

convert_residues_part <- function(residues) {
  encoding <- residues$encoding
  if (!is.null(encoding)) {
    encoding <- as.list(encoding)
    check_members(encoding, "residues$encoding", c("fill", "color"))
    for (channel in names(encoding)) {
      encoding[[channel]] <- residue_channel(
        encoding[[channel]], paste0("residues$encoding$", channel)
      )
    }
    residues$encoding <- encoding
  }
  if (!is.null(residues$letters)) {
    residues$letters <- as.list(residues$letters)
    check_members(residues$letters, "residues$letters", "show")
  }
  residues
}

# A residue channel's color object, `{}` where it writes neither member
residue_channel <- function(channel, what) {
  channel <- as.list(channel)
  check_members(channel, what, c("field", "scale"))
  check_one_of(channel$field, paste0(what, "$field"), c("letter", "feature"))
  record <- drop_null(list(field = channel$field,
                           scale = convert_residue_scale(channel$scale)))
  if (length(record) > 0) record else empty_object()
}

# The 11.x `residueColor`: `field: "residue"` on the fill reads the letter,
# and the letters' channel reads the letter whatever its field
lift_residue_color <- function(color) {
  check_one_of(color$channel, "residue_color's channel", c("fill", "color"))
  check_one_of(color$field, "residue_color's field", c("feature", "residue"))
  channel <- color$channel %||% "fill"
  field <- if (channel == "fill" && identical(color$field, "residue")) "letter"
  record <- drop_null(list(field = field,
                           scale = convert_residue_scale(color$scale)))
  list(encoding = stats::setNames(
    list(if (length(record) > 0) record else empty_object()), channel
  ))
}

# a named empty list, which serializes as `{}` where list() would be `[]`
empty_object <- function() stats::setNames(list(), character(0))

convert_residue_scale <- function(scale) {
  named <- !is.null(names(scale)) && all(nzchar(names(scale)))
  if (is.null(scale)) {
    NULL
  } else if (is.list(scale) && named &&
             all(names(scale) %in% c("scheme", "domain", "range"))) {
    drop_null(list(
      scheme = scale$scheme,
      domain = if (!is.null(scale$domain)) I(as.character(unlist(scale$domain))),
      range = if (!is.null(scale$range)) I(css_color(as.character(unlist(scale$range))))
    ))
  } else if (named) {
    list(domain = I(names(scale)),
         range = I(css_color(unname(as.character(unlist(scale))))))
  } else if (is.character(scale) && length(scale) == 1) {
    list(scheme = scale)
  } else {
    stop("residues must be a scheme name, a named vector of colors ",
         "such as c(K = \"#1f77b4\"), or list(encoding =, letters =)")
  }
}

check_one_of <- function(value, what, choices) {
  if (!is.null(value) && !(length(value) == 1 && value %in% choices)) {
    stop(what, " must be ", paste0("'", choices, "'", collapse = " or "),
         ", got ", paste0("'", value, "'", collapse = ", "))
  }
}

deprecated <- function(old, new) {
  warning(old, " is deprecated, the react-msaview 11 spelling; use ", new,
          call. = FALSE)
}

deprecated_arg <- function(value, old, new) {
  if (!is.null(value)) deprecated(old, new)
  value
}

# A record's 11.x member `old` moved to `new`, which wins where both are
# written
lift_member <- function(record, old, new, what) {
  if (!is.null(record[[old]])) {
    deprecated(paste0(what, "'s ", old), new)
    record[[new]] <- record[[new]] %||% record[[old]]
    record[[old]] <- NULL
  }
  record
}

# A record's member holding the 11.x value `old`, read as `new`
lift_value <- function(record, member, old, new, what) {
  if (identical(record[[member]], old)) {
    deprecated(paste0(what, "'s ", member, " = \"", old, "\""),
               paste0(member, " = \"", new, "\""))
    record[[member]] <- new
  }
  record
}

# `x` with the member at `path` set to `value`, creating the lists on the way;
# with `replace = FALSE` a member already set keeps its value
set_in <- function(x, path, value, replace = TRUE) {
  x <- if (is.list(x)) x else list()
  if (length(path) == 1) {
    if (replace || is.null(x[[path]])) x[[path]] <- value
  } else {
    x[[path[[1]]]] <- set_in(x[[path[[1]]]], path[-1], value, replace)
  }
  x
}

sanitize_names_or_null <- function(x) {
  if (is.null(x)) NULL else sanitize_names(x)
}

convert_tree <- function(tree) {
  if (is.null(tree)) return(NULL)

  text <- read_text(tree)
  if (!is.null(text)) return(text)

  if (inherits(tree, "phylo")) {
    return(phylo_to_newick(tree))
  }

  if (inherits(tree, "treedata")) {
    need_pkg("treeio", "convert treedata objects")
    return(phylo_to_newick(treeio::as.phylo(tree)))
  }

  if (inherits(tree, "ggtree") || inherits(tree, "gg")) {
    return(extract_tree_from_ggtree(tree))
  }

  stop("Unsupported tree input type: ", class(tree)[1],
       ". Expected a file path, Newick string, phylo, treedata, or ggtree object.")
}

is_url <- function(x) {
  is.character(x) && length(x) == 1 && grepl("^(https?|ftp)://", x)
}

check_url <- function(x) {
  if (!is.null(x) && !is_url(x)) {
    stop("expected one http(s) or ftp URL, got ", deparse(x))
  }
  x
}

uri_location <- function(x) {
  if (is_url(x)) list(uri = x, locationType = "UriLocation") else NULL
}

# A row name as every side writes it: the viewer reads a FASTA name up to its
# first whitespace, so whitespace becomes an underscore. ape keeps the quotes of
# a quoted Newick label in `tip.label`, and they come off here.
sanitize_names <- function(x) {
  x <- as.character(x)
  quoted <- !is.na(x) & grepl("^'.*'$", x) & nchar(x) > 1
  x[quoted] <- gsub("''", "'", substr(x[quoted], 2, nchar(x[quoted]) - 1),
                    fixed = TRUE)
  gsub("[[:space:]]+", "_", x, perl = TRUE)
}

# Indexes by position, not by name, since a lookup by name gives every duplicate
# the first match. An unnamed entry gets a placeholder header.
to_fasta <- function(seqs) {
  nms <- names(seqs)
  if (is.null(nms)) nms <- rep("", length(seqs))
  blank <- is.na(nms) | nms == ""
  nms[blank] <- paste0("seq", seq_along(seqs))[blank]
  paste0(">", sanitize_names(nms), "\n", as.character(seqs), collapse = "\n")
}

# Labels as Newick writes them, quoted where one holds a character of the
# grammar. A node with no label is empty.
newick_labels <- function(x) {
  x <- sanitize_names(x)
  x[is.na(x)] <- ""
  special <- grepl("[,:;()\\[\\]'\"]", x, perl = TRUE)
  x[special] <- paste0("'", gsub("'", "''", x[special], fixed = TRUE), "'")
  x
}

phylo_to_newick <- function(phy) {
  need_pkg("ape", "convert tree objects")
  tips <- newick_labels(phy$tip.label)
  labels <- c(tips, newick_labels(phy$node.label))
  # ape writes a dash for the brackets, commas and colons of a label, quoted or
  # not, so it writes a token per label and the labels go in after
  tokens <- paste0("@", seq_along(labels), "@")
  is_tip <- seq_along(labels) <= length(tips)
  phy$tip.label <- tokens[is_tip]
  if (!is.null(phy$node.label)) phy$node.label <- tokens[!is_tip]
  newick <- ape::write.tree(phy)
  at <- gregexpr("@[0-9]+@", newick)
  written <- as.integer(gsub("@", "", regmatches(newick, at)[[1]]))
  regmatches(newick, at) <- list(labels[written])
  newick
}

# Each track serializes as one JSON object. The 11.x spellings lift: `kind`
# to `mark`, `arc` to `link`, `strip` to `rect`, a text track's `data` to
# `values` and `encoding.fill` to `encoding.color`. A bare `color` is shorthand
# for `encoding.color.value`, which a written `encoding.color` wins over.
convert_column_tracks <- function(tracks) {
  if (is.null(tracks)) return(NULL)
  if (!is.list(tracks)) {
    stop("column_tracks must be a list of tracks, each a list with id, name and mark")
  }
  tracks <- unname(lapply(tracks, function(track) {
    what <- "a column track"
    track <- lift_mark(as.list(track), what)
    for (field in c("id", "name", "mark")) {
      if (is.null(track[[field]])) stop("column track is missing '", field, "'")
    }
    track <- lift_value(track, "mark", "arc", "link", what)
    track <- lift_value(track, "mark", "strip", "rect", what)
    check_one_of(track$mark, "a column track's mark",
                 c("bar", "rect", "text", "link", "features"))
    track <- lift_member(track, "data", "values", what)
    if (track$mark == "features") track <- lift_position(track, what)
    encoding <- lift_member(as.list(track$encoding), "fill", "color",
                            paste0(what, "'s encoding"))
    if (!is.null(track$color)) {
      encoding$color <- encoding$color %||% list(value = track$color)
      track$color <- NULL
    }
    if (!is.null(encoding$color)) {
      encoding$color <- if (track$mark == "features") {
        convert_field_color(encoding$color, "a features track's color",
                            constant = TRUE)
      } else {
        convert_color(encoding$color, paste0("a ", track$mark,
                                             " track's color"))
      }
    }
    if (!is.null(encoding$y$scale)) {
      check_value_scale_type(encoding$y$scale$type)
    }
    if (!is.null(encoding$text)) {
      encoding$text <- convert_text_channel(encoding$text,
                                            "a features track's text")
    }
    track$encoding <- if (length(encoding) > 0) encoding
    # a one-column vector would unbox to a scalar; I() keeps it an array, and
    # a text track's string stays one string
    if (!is.null(track$row)) track$row <- sanitize_names(track$row)
    if (!is.null(track$values)) {
      track$values <- if (track$mark == "text") {
        paste(unlist(track$values), collapse = "")
      } else {
        I(to_numbers(unlist(track$values)))
      }
    }
    if (!is.null(track$arcs)) track$arcs <- convert_arcs(track$arcs)
    if (!is.null(track$features)) {
      track$features <- convert_spans(track$features, "a features track")
    }
    if (track$mark == "features" && is.null(track$features)) {
      stop("a features track needs 'features', its spans")
    }
    track
  }))
  check_track_ids(track_ids(tracks))
  tracks
}

# the ids of the tracks the viewer computes or draws itself
viewer_track_ids <- c("conservation", "property-conservation", "sequence-logo",
                      "position-ruler", "base-pairs", "reference-row",
                      "highlight-brackets")

track_ids <- function(tracks) {
  vapply(tracks, function(track) as.character(track$id), character(1))
}

# The viewer looks a track's content up by its id, so two tracks sharing one
# draw the same values
check_track_ids <- function(ids) {
  for (id in intersect(ids, viewer_track_ids)) {
    stop("'", id, "' is the id of the viewer's own track; give the column ",
         "track another id", call. = FALSE)
  }
  for (id in unique(ids[duplicated(ids)])) {
    stop("two column tracks have the id '", id, "'; give each its own",
         call. = FALSE)
  }
}

# `id`, or the first of `id-2`, `id-3`, ... that is not taken
free_track_id <- function(id, taken) {
  tries <- c(id, paste0(id, "-", seq_along(taken) + 1))
  setdiff(tries, taken)[1]
}

# as.numeric() of a factor gives its level numbers, which is what a factor of
# categories draws by, and a factor of numbers is read by its labels
to_numbers <- function(x) {
  if (is.factor(x)) {
    labels <- as.character(x)
    numbers <- suppressWarnings(as.numeric(labels))
    if (all(!is.na(numbers) | is.na(labels))) return(numbers)
  }
  as.numeric(x)
}

# An arc track's pairs, as a data frame of start/end (+ optional color and
# value) or a list of such lists. Both land as a JSON array of objects, and a
# single arc stays an array rather than unboxing to one object. An NA leaves
# its field out of that arc, so it takes the track's color.
convert_arcs <- function(arcs) {
  if (is.data.frame(arcs)) {
    if (!all(c("start", "end") %in% names(arcs))) {
      stop("an arc data frame must have 'start' and 'end' columns")
    }
    arcs <- lapply(seq_len(nrow(arcs)), function(i) as.list(arcs[i, ]))
  }
  if (!is.list(arcs)) {
    stop("arcs must be a data frame or a list of lists with start and end")
  }
  I(lapply(arcs, function(arc) {
    arc <- arc[!vapply(arc, function(v) length(v) == 1 && is.na(v), logical(1))]
    for (field in c("start", "end")) {
      if (is.null(arc[[field]])) stop("arc is missing '", field, "'")
      arc[[field]] <- to_numbers(arc[[field]])
    }
    if (!is.null(arc$color)) arc$color <- css_color(as.character(arc$color))
    if (!is.null(arc$value)) arc$value <- to_numbers(arc$value)
    arc
  }))
}

convert_gff <- function(gff) {
  if (is.null(gff)) return(NULL)

  text <- read_text(gff)
  if (!is.null(text)) return(text)

  stop("Unsupported gff input type: ", class(gff)[1],
       ". Expected a file path, GFF3 string, URL, or data frame.")
}

# A data frame of features as the viewer's `features` layer: one object per
# row with `row`, `start` and `end`, and every other column as a field. `row`
# may come as `seqname` or `seqnames`, the names a GFF-shaped frame from
# rtracklayer or an older msaview call carries, and `type` as `feature`. A
# missing value leaves the field out of that feature, and a strand other than
# + or - (GFF's "." or Bioconductor's "*") draws no arrow.
convert_features <- function(df) {
  if (!is.data.frame(df)) return(NULL)
  aliases <- c(seqname = "row", seqnames = "row", feature = "type")
  for (from in intersect(names(aliases), names(df))) {
    if (!(aliases[[from]] %in% names(df))) {
      names(df)[names(df) == from] <- aliases[[from]]
    }
  }
  if (!("row" %in% names(df))) {
    stop("a features data frame needs a 'row' (or 'seqname') column, got ",
         paste(names(df), collapse = ", "))
  }
  df$row <- sanitize_names(df$row)
  convert_spans(df, "a features data frame")
}

# Spans as a JSON array of objects, one per data frame row, with `start` and
# `end` and every other column as a field. A missing value leaves the field out
# of that span, and a strand other than + or - (GFF's "." or Bioconductor's
# "*") draws no arrow. A list of lists passes through as the array.
convert_spans <- function(spans, what) {
  if (!is.data.frame(spans)) {
    if (!is.list(spans)) {
      stop(what, " takes a data frame of spans or a list of them")
    }
    return(I(unname(lapply(spans, as.list))))
  }
  if (!all(c("start", "end") %in% names(spans))) {
    stop(what, " needs 'start' and 'end' columns")
  }
  if ("strand" %in% names(spans)) {
    spans$strand <- ifelse(spans$strand %in% c("+", "-"),
                           as.character(spans$strand), NA)
  }
  columns <- lapply(spans, function(col) {
    if (is.factor(col)) as.character(col) else col
  })
  I(lapply(seq_len(nrow(spans)), function(i) {
    span <- lapply(columns, function(col) col[[i]])
    span[!vapply(span, is.na, logical(1))]
  }))
}

# ggtree keeps the tree it drew: get.tree() reads it back from the plot, and
# when that fails the plot's $data is a tbl_tree that as.phylo() rebuilds
extract_tree_from_ggtree <- function(p) {
  need_pkg("treeio", "extract a tree from a ggtree object")
  candidates <- list(
    function() treeio::get.tree(p),
    function() treeio::as.phylo(p$data)
  )
  for (get in candidates) {
    phy <- tryCatch(treeio::as.phylo(get()), error = function(e) NULL)
    if (inherits(phy, "phylo")) {
      return(phylo_to_newick(phy))
    }
  }
  stop("Could not extract tree from ggtree object. ",
       "Pass the phylo object directly instead, e.g. msaview(tree = tree)")
}
