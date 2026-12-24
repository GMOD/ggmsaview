#' Add a layer to an MSA viewer
#'
#' Composes a viewer with a layer, in the way ggplot2 and ggtree compose a plot
#' with a geom. \code{msaview()} takes every layer as an argument too, and these
#' build the same viewer one piece at a time, each call reading a data frame.
#'
#' @param e1 An \code{msaview} htmlwidget.
#' @param e2 A layer from \code{\link{geom_msa_highlight}},
#'   \code{\link{geom_msa_clade}}, \code{\link{geom_msa_track}},
#'   \code{\link{geom_msa_domains}}, \code{\link{geom_msa_mark}},
#'   \code{\link{geom_msa_rowdata}}, \code{\link{geom_msa_strip}},
#'   \code{\link{geom_msa_features}}, \code{\link{geom_msa_bar}},
#'   \code{\link{geom_msa_point}}, \code{\link{geom_msa_text}},
#'   \code{\link{geom_msa_nodepoint}}, \code{\link{geom_msa_tiplab}},
#'   \code{\link{geom_msa_featurelab}},
#'   \code{\link{scale_residue_color}},
#'   \code{\link{scale_row_color}}, \code{\link{theme_msa}},
#'   \code{\link{coord_msa}}, \code{\link{coord_msa_row}},
#'   \code{\link{geom_msa_selection}},
#'   \code{\link{filter_msa_rows}}, \code{\link{arrange_msa_rows}} or
#'   \code{\link{facet_msa_rows}}.
#' @return The viewer, carrying the layer.
#'
#' @examples
#' \dontrun{
#' library(ggmsaview)
#'
#' variants <- data.frame(
#'   row = c("Human", "Human"),
#'   start = c(248, 273),
#'   end = c(248, 273),
#'   label = c("R248Q", "R273H")
#' )
#'
#' msaview(msa = "p53.aln", tree = "p53.nh") +
#'   geom_msa_domains("p53-domains.gff") +
#'   geom_msa_highlight(variants) +
#'   scale_residue_color("clustal", channel = "color") +
#'   theme_msa("dark", col_width = 14)
#' }
#' @export
"+.msaview" <- function(e1, e2) {
  if (inherits(e2, "gg")) {
    stop("a ggplot2 layer, scale, label or theme goes on the ggplot2 figure: ",
         "msaview_plot(widget) + ", deparse(substitute(e2))[1], call. = FALSE)
  }
  if (!inherits(e2, "msaview_layer")) {
    stop("the right side of + must be an ggmsaview layer, such as ",
         "geom_msa_track() or theme_msa(), got a '", class(e2)[1], "'")
  }
  if (!is.null(e2$set$highlightColumns) &&
      !is.null(e1$x$props$highlightColumns)) {
    warning("highlight columns replace the ones already set: give every ",
            "column in one `columns =`", call. = FALSE)
  }
  for (prop in names(e2$set)) {
    e1$x$props[[prop]] <- e2$set[[prop]]
  }
  if (!is.null(e2$append$columnTracks)) {
    e2$append$columnTracks <- place_tracks(e2, e1$x$props$columnTracks)
  }
  # an unnamed list of one serializes as a JSON array, so appending needs no I()
  for (prop in names(e2$append)) {
    e1$x$props[[prop]] <- c(e1$x$props[[prop]], e2$append[[prop]])
  }
  for (edit in e2$update) {
    e1$x$props <- edit(e1$x$props)
  }
  e1
}

# From R 4.3, `+` between two classes that each have a method asks the left side
# first. With no answer here ggplot2 takes `widget + theme_bw()` and returns
# NULL.
#' @rawNamespace if (getRversion() >= "4.3.0") S3method(chooseOpsMethod, msaview)
chooseOpsMethod.msaview <- function(x, y, mx, my, cl, reverse) TRUE

# A track layer's tracks, beside the ones the viewer already carries. An id
# geom_msa_track() made from the track's name gets a number where it is taken,
# and an id the caller gave twice is an error.
place_tracks <- function(layer, present) {
  tracks <- layer$append$columnTracks
  if (!is.null(layer$id_from_name)) {
    tracks[[1]]$id <- free_track_id(layer$id_from_name,
                                    c(viewer_track_ids, track_ids(present)))
  }
  check_track_ids(track_ids(c(present, tracks)))
  tracks
}

# `set` replaces a prop, `append` adds to a list-valued one, and `update`
# holds functions of the props, named by the member each edits, such as
# `rows.filter`, for a layer writing into a part. A NULL in `set` would drop
# the prop, so the constructors leave it out instead.
msa_layer <- function(set = list(), append = list(), update = list()) {
  structure(list(set = drop_null(set), append = append,
                 update = drop_null(update)),
            class = "msaview_layer")
}

drop_null <- function(x) x[!vapply(x, is.null, logical(1))]

# an `update` setting the member at `path`, or adding `value` to its list
set_at <- function(path, value) {
  if (!is.null(value)) function(props) set_in(props, path, value)
}

append_at <- function(path, value) {
  function(props) set_in(props, path, c(Reduce(`[[`, path, props), value))
}

#' @export
print.msaview_layer <- function(x, ...) {
  props <- c(names(x$set), names(x$append), names(x$update))
  cat("<ggmsaview layer>", paste(props, collapse = ", "), "\n")
  invisible(x)
}

# Reads one field off a data frame row, or NULL when the column is absent or
# the cell is NA, so a frame carrying only start and end produces highlights
# with only those fields, and an NA color takes the default.
field_of <- function(df, i, name) {
  value <- if (name %in% names(df)) df[[name]][[i]]
  if (length(value) == 1 && is.na(value)) NULL else value
}

#' Highlight columns, residues or rows
#'
#' Marks a span with a bordered band and an optional label. A data frame gives
#' one highlight per row, read from the columns \code{start}, \code{end},
#' \code{row}, \code{label}, \code{color} and \code{mark}, whichever it
#' carries. The arguments give one highlight on their own.
#'
#' Coordinates are 1-based and inclusive. \code{start} and \code{end} alone
#' count alignment columns; with \code{row} they count that row's own residues,
#' and the viewer places the band on the columns those residues land in.
#'
#' @param data A data frame of highlights, or NULL to use the arguments.
#' @param columns Alignment columns (1-based) to highlight, as a numeric
#'   vector. The viewer draws each run of adjacent columns as one band.
#' @param start,end The span, 1-based and inclusive.
#' @param row A row name, making the span residues of that row.
#' @param rows Row names to tint whole rows.
#' @param label Text drawn beside the band.
#' @param color A CSS color for the band.
#' @param mark \code{"band"} (the default) fills the span; \code{"bracket"}
#'   outlines it and draws a labeled bracket in a strip above the alignment,
#'   with nested spans stacked into lanes.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' variants <- data.frame(row = "Human", start = 248, end = 248, label = "R248Q")
#' msaview(msa = "p53.aln") + geom_msa_highlight(variants)
#'
#' msaview(msa = "p53.aln") + geom_msa_highlight(start = 100, end = 288)
#' }
#' @export
geom_msa_highlight <- function(data = NULL, start = NULL, end = NULL,
                               row = NULL, rows = NULL, label = NULL,
                               color = NULL, columns = NULL, mark = NULL) {
  ignored <- function(args, with) {
    given <- names(Filter(Negate(is.null), args))
    if (length(given) > 0) {
      warning("geom_msa_highlight ignores ", paste(given, collapse = ", "),
              " with ", with, call. = FALSE)
    }
  }
  if (!is.null(columns) && is.null(data) && is.null(start) && is.null(rows)) {
    ignored(list(end = end, row = row, label = label, color = color,
                 mark = mark), "columns alone")
    return(msa_layer(
      set = list(highlightColumns = convert_highlight_columns(columns))
    ))
  }
  if (is.data.frame(data)) {
    ignored(list(start = start, end = end, row = row, rows = rows,
                 label = label, color = color, mark = mark),
            "a data frame: give them as its columns")
    if (!all(c("start", "end") %in% names(data))) {
      stop("a highlight data frame must have 'start' and 'end' columns, got ",
           paste(names(data), collapse = ", "))
    }
    highlights <- lapply(seq_len(nrow(data)), function(i) {
      drop_null(list(
        start = data$start[[i]],
        end = data$end[[i]],
        row = field_of(data, i, "row"),
        label = field_of(data, i, "label"),
        color = field_of(data, i, "color"),
        mark = field_of(data, i, "mark")
      ))
    })
  } else if (!is.null(data)) {
    stop("geom_msa_highlight takes a data frame, got a '", class(data)[1], "'")
  } else if (is.null(rows) && (is.null(start) || is.null(end))) {
    stop("geom_msa_highlight needs a data frame, a start and end, or rows")
  } else {
    highlights <- list(drop_null(list(
      start = start, end = end, row = row, rows = rows,
      label = label, color = color, mark = mark
    )))
  }
  msa_layer(
    append = list(highlights = convert_highlights(highlights)),
    set = list(highlightColumns = convert_highlight_columns(columns))
  )
}

#' Mark a clade of the tree
#'
#' \code{mark = "band"} fills the rows of a clade with a translucent
#' rectangle, from the clade's common ancestor across the tree and the
#' alignment, which is ggtree's \code{geom_hilight}.
#' \code{mark = "bracket"} draws a bar beside the rows carrying
#' \code{label}, which is \code{geom_cladelab}, or \code{geom_strip} over a
#' \code{range}. \code{op = "collapse"} and \code{op = "focus"} open the
#' viewer with the clade collapsed, or with the rest of the tree hidden.
#' \code{op = "rotate"} swaps the order of the clade's children, which is
#' ggtree's \code{rotate}. An \code{op} needs \code{mrca}, and draws no mark
#' unless \code{mark} names one; with neither, the clade draws a band.
#'
#' \code{mrca} names tips whose most recent common ancestor is the clade, and
#' \code{range} names the first and last tip of a run in display order, which
#' need not be monophyletic. \code{tips} is the number of tips the clade
#' covers: a clade that resolves to a different number is dropped, so a
#' re-rooted tree loses the mark rather than putting it on another clade.
#'
#' @param mrca Tip names whose common ancestor is the clade.
#' @param tips The number of tips the clade covers.
#' @param range The first and last tip of a run, in display order.
#' @param color A CSS color for the band, or for a bracket's bar and label.
#' @param label Text naming the clade, drawn by the bracket mark and by a
#'   band carrying one.
#' @param mark What to draw over the clade: \code{"band"} or
#'   \code{"bracket"}. The 11.x \code{"highlight"}, \code{"collapse"},
#'   \code{"focus"} and \code{"rotate"} warn and read as \code{"band"} and as
#'   \code{op}.
#' @param op What to do to the clade's node: \code{"collapse"},
#'   \code{"focus"} or \code{"rotate"}.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   geom_msa_clade(c("Gs/TW/TNC1/2015", "Ck/TW/a174/2015"), tips = 47,
#'                  color = "#fff3c4", label = "2.3.4.4 H5Nx") +
#'   geom_msa_clade(c("Gs/TW/TNC1/2015", "Ck/TW/a174/2015"), tips = 47,
#'                  mark = "bracket", label = "2.3.4.4 H5Nx") +
#'   geom_msa_clade(c("Dk/VN/1/2005", "Ck/VN/2/2005"), tips = 12,
#'                  op = "collapse")
#' }
#' @export
geom_msa_clade <- function(mrca = NULL, tips = NULL, range = NULL,
                           color = NULL, label = NULL, mark = NULL,
                           op = NULL) {
  clade <- drop_null(list(
    mrca = mrca, range = range, tips = tips, mark = mark, op = op,
    color = color, label = label
  ))
  msa_layer(append = list(clades = convert_clades(list(clade))))
}

#' A track of your own numbers, text, links or spans
#'
#' Draws a track above the alignment, beside the conservation tracks the viewer
#' computes. A data frame supplies the values from the column \code{value}
#' names, and a numeric vector supplies them directly. \code{mark = "bar"}
#' draws each value as a bar, and \code{mark = "rect"} as a cell the full
#' track height, a heatmap row of a per-residue score such as pLDDT.
#'
#' A bar, rect, text or link track colors its own values through a scale: a
#' bar's or a rect's numbers, a text track's characters, or the
#' \code{value} column of a link data frame. The scale arguments
#' \code{\link{scale_row_color}} takes describe it, and the track's
#' \code{name} titles its legend unless \code{title} does. Without any of
#' them a bar, text or link track draws in \code{color}, and a rect colors
#' each distinct value from the default palette. A link's own \code{color}
#' column wins over the scale.
#'
#' A bar's height reads its value through a linear scale from
#' \code{domain_min} (default 0) to \code{domain_max} (default 1), or with
#' \code{log = TRUE} a log scale whose unset ends follow the track's positive
#' values, clipped at \code{domain_quantile}. On a bar track these three
#' arguments set the height scale, and a color ramp's ends follow the values;
#' on every other mark they set the color ramp's ends.
#'
#' \code{mark = "features"} draws spans with the mark
#' \code{\link{geom_msa_features}} draws in each row: an arrow where a span
#' has a \code{strand}, a box otherwise, labeled where the text fits. Its data
#' frame has one span per row, with \code{start} and \code{end}, 1-based and
#' inclusive, and optionally \code{strand} (\code{"+"} or \code{"-"}),
#' \code{color}, which wins over any scale, and other columns, which are
#' fields \code{fill} and \code{label} read. Spans that overlap pack into
#' lanes.
#'
#' \code{row} indexes the values or spans by the residues of that row. Without
#' it they index alignment columns.
#'
#' @param data A data frame holding the values or the spans, a numeric vector
#'   of values, a string of one character per column, or NULL when
#'   \code{values} or \code{arcs} carries the track.
#' @param name The track's label, shown beside it.
#' @param id A stable id for the track, which no other track has. When absent it
#'   is made from \code{name}, with a number added where another track or one of
#'   the viewer's own, such as \code{conservation}, has it.
#' @param mark \code{"bar"}, \code{"rect"}, \code{"text"}, \code{"link"} or
#'   \code{"features"}.
#' @param value The column of \code{data} holding the values.
#' @param values The values themselves: numbers, one per column, or for a
#'   text track a string of one character per column.
#' @param range The colors or palette name of the track's color scale, as
#'   \code{\link{scale_row_color}} takes them. A named vector, such as
#'   \code{c("1" = "#dddddd")} for a text track, colors the values it names,
#'   its names read as \code{domain}. For a features track, the scale of
#'   \code{fill}.
#' @param arcs Pairs a link joins by a curve, as a data frame with
#'   \code{start} and \code{end} columns and an optional \code{color} and
#'   \code{value}, the number the color scale reads.
#' @param row A row name, indexing the values by that row's residues.
#' @param domain_max For a bar track, the value drawn at full height, default
#'   1. For any other mark, the high end of a color ramp.
#' @param domain_min For a bar track, the value drawn at no height, default 0.
#'   For any other mark, the low end of a color ramp. Unset, the lowest value.
#' @param domain_quantile For a bar track, the quantile an unset end of a log
#'   height scale follows. For any other mark, the quantile an unset end of a
#'   color ramp follows.
#' @param log \code{TRUE} draws a bar track's heights on a log scale.
#' @param color The one color a bar, rect, text or link track draws in when
#'   no scale argument is given. These tracks color their own values, so
#'   \code{color} names no field.
#' @param height The track's pixel height.
#' @param fill The span field to color a features track's spans by, or with
#'   \code{I()} one color for every span, such as \code{I("#cccccc")}.
#' @param label The span field drawn inside each span.
#' @param position How a features track's overlapping spans share its height:
#'   \code{"pile"} (the default) packs them into lanes, and
#'   \code{"strandpile"} puts forward spans above reverse ones.
#' @param kind,text Deprecated: the 11.x names of \code{mark} and
#'   \code{values}. \code{kind = "strip"} and \code{"arc"} read as
#'   \code{"rect"} and \code{"link"}.
#' @inheritParams scale_row_color
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' dnds <- data.frame(value = runif(200, 0, 2))
#' msaview(msa = "cds.aln") +
#'   geom_msa_track(dnds, name = "dN/dS", domain_max = 2, color = "#c0392b")
#'
#' msaview(msa = "cds.aln") +
#'   geom_msa_track(dnds, name = "dN/dS", domain_max = 2, type = "threshold",
#'                  domain = 1, range = c("#2c7fb8", "#d7301f"))
#'
#' plddt <- data.frame(value = c(96.2, 94.8, 71.3, 48.0, 33.5))
#' msaview(msa = "insulin.aln") +
#'   geom_msa_track(plddt, name = "pLDDT", mark = "rect", row = "Human",
#'                  type = "threshold", domain = c(50, 70, 90),
#'                  range = c("#ff7d45", "#ffdb13", "#65cbf3", "#0053d6"),
#'                  labels = c("very low", "low", "confident", "very high"))
#'
#' contacts <- data.frame(start = c(10, 40), end = c(120, 160),
#'                        value = c(0.9, 0.4))
#' msaview(msa = "kinase.aln") +
#'   geom_msa_track(name = "contacts", mark = "link", arcs = contacts,
#'                  type = "linear", range = "viridis")
#'
#' ss <- data.frame(start = c(33, 48, 91), end = c(43, 50, 97),
#'                  type = c("helix", "strand", "helix"))
#' msaview(msa = "insulin.aln") +
#'   geom_msa_track(ss, name = "Secondary structure", mark = "features",
#'                  row = "Human", fill = "type", label = "type",
#'                  range = c(helix = "#e15759", strand = "#edc948"))
#' }
#' @export
geom_msa_track <- function(data = NULL, name = NULL, id = NULL, mark = "bar",
                           value = "value", values = NULL, range = NULL,
                           arcs = NULL, row = NULL, domain_max = NULL,
                           color = NULL, height = NULL, fill = NULL,
                           label = NULL, position = NULL, domain = NULL,
                           title = NULL, type = NULL, domain_min = NULL,
                           domain_mid = NULL, domain_quantile = NULL,
                           reverse = NULL, labels = NULL, unknown = NULL,
                           invalid = NULL, invalid_label = NULL, log = NULL,
                           kind = NULL, text = NULL, missing_label = NULL) {
  if (is.null(name)) {
    stop("geom_msa_track needs a name")
  }
  what <- "geom_msa_track"
  mark <- lift_value(
    lift_value(list(mark = deprecated_arg(kind, "kind", "mark") %||% mark),
               "mark", "strip", "rect", what),
    "mark", "arc", "link", what
  )$mark
  values <- values %||% deprecated_arg(text, "text", "values")
  if (!is.null(log) && mark != "bar") {
    stop("log sets a bar track's height scale; a color ramp takes ",
         "type = \"log\"")
  }
  features <- NULL
  if (is.data.frame(data)) {
    if (mark == "features") {
      features <- data
    } else if (mark == "link" && is.null(arcs)) {
      arcs <- data
    } else if (!value %in% names(data)) {
      stop("the track data frame has no '", value, "' column, got ",
           paste(names(data), collapse = ", "))
    } else {
      values <- data[[value]]
    }
  } else if (is.numeric(data) || (is.character(data) && length(data) == 1)) {
    values <- data
  } else if (!is.null(data)) {
    stop("geom_msa_track takes a data frame, a numeric vector or a string, ",
         "got a '", class(data)[1], "'")
  }

  encoding <- if (mark == "features") {
    if (!is.null(color)) {
      deprecated("a features track's color",
                 if (is.null(fill)) "fill = I(color)" else "unknown = color")
      unknown <- unknown %||% if (!is.null(fill)) color
      fill <- fill %||% I(color)
    }
    scale <- color_members(
      range, domain, title, type, domain_min, domain_max, domain_mid,
      domain_quantile, reverse, labels, unknown, invalid, invalid_label,
      missing_label
    )
    drop_null(list(
      color = if (!is.null(fill)) {
        aesthetic_color(fill, scale, "a features track's fill")
      },
      text = if (!is.null(label)) list(field = label)
    ))
  } else {
    if (!is.null(fill)) {
      stop("a ", mark, " track colors its own values, so it takes no fill ",
           "field; color = gives it one color")
    }
    bar <- mark == "bar"
    color_scale <- color_members(
      range, domain, title, type,
      if (!bar) domain_min, if (!bar) domain_max, domain_mid,
      if (!bar) domain_quantile, reverse, labels, unknown, invalid,
      invalid_label, missing_label
    )
    drop_null(list(
      color = if (length(color_scale) > 0) {
        color_scale
      } else if (!is.null(color)) {
        list(value = as.character(unclass(color)))
      },
      y = if (bar) value_scale(domain_min, domain_max, domain_quantile, log)
    ))
  }
  track <- drop_null(list(
    id = id %||% free_track_id(slug(name), viewer_track_ids),
    name = name, mark = mark, values = values,
    arcs = arcs, features = features, row = row, height = height,
    position = position, encoding = if (length(encoding) > 0) encoding
  ))
  layer <- msa_layer(
    append = list(columnTracks = convert_column_tracks(list(track)))
  )
  layer$id_from_name <- if (is.null(id)) slug(name)
  layer
}

# a name with no Latin letter or digit leaves nothing, and takes "track"
slug <- function(name) {
  id <- gsub("^-+|-+$", "", gsub("[^a-z0-9]+", "-", tolower(name)))
  if (nzchar(id)) id else "track"
}

#' Domain annotations over the alignment
#'
#' Draws each annotation as a box across the columns it covers, in a color per
#' feature type, with a legend. Takes a GFF3 file, a URL the viewer fetches,
#' GFF3 text, or a data frame of features with \code{row} (or
#' \code{seqname}), \code{start} and \code{end} columns, whose other
#' columns are fields an encoding can read. See the \code{gff} argument of
#' \code{\link{msaview}}.
#'
#' \code{react-msaview-cli interpro} builds the file from InterPro's
#' precomputed matches.
#'
#' @param gff The annotations.
#' @param gff_url A URL the viewer fetches the GFF from, the same as passing
#'   the URL as \code{gff}.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "p53.aln") + geom_msa_domains("p53-domains.gff")
#' }
#' @export
geom_msa_domains <- function(gff = NULL, gff_url = NULL) {
  if (!is.null(gff_url)) {
    if (!is.null(gff)) {
      warning("geom_msa_domains ignores gff where gff_url is given",
              call. = FALSE)
    }
    return(msa_layer(set = list(gffUrl = check_url(gff_url))))
  }
  if (is.null(gff)) {
    stop("geom_msa_domains needs a gff or a gff_url")
  }
  if (is_url(gff)) {
    return(msa_layer(set = list(gffFilehandle = uri_location(gff))))
  }
  if (is.data.frame(gff)) {
    return(msa_layer(set = list(features = convert_features(gff))))
  }
  msa_layer(set = list(gff = convert_gff(gff)))
}

#' A feature mark over the alignment's cells
#'
#' Draws the spans of the features the GFF carries over the alignment's cells,
#' the ones \code{filter} keeps, with the span mark
#' \code{\link{geom_msa_features}} draws in a panel: an arrow where a feature
#' has a strand, a box otherwise. Each call adds one mark, drawn over the
#' cells and under the letters after the marks added before it. Without any,
#' the viewer draws one mark over every feature, the domain overlay; the first
#' \code{geom_msa_mark()} replaces it, so a mark with no \code{filter} keeps
#' every feature drawn.
#'
#' A mark as tall as the row covers its cells, over the residue colors too,
#' and a letter on it contrasts against the last such span covering it. A
#' shorter mark is a bar at the foot of the row, which the viewer parts from
#' the residue colors by a strip of the background. With neither \code{height} nor
#' \code{band} the mark follows the \code{field} of
#' \code{\link{scale_residue_color}}: as tall as the row under
#' \code{"feature"}, the default, and a bar under \code{"letter"}.
#' \code{position = "pile"} packs overlapping spans into sub-rows instead,
#' and reads no height.
#'
#' \code{fill} names a field the spans are colored by, through a scale taking
#' the arguments \code{\link{scale_row_color}} takes, and the mark lists its
#' legend; \code{fill = I("#bbbbbb")} paints every span one color. Without
#' \code{fill} a span takes the color \code{\link{scale_row_color}} gives
#' the features (\code{channel = "features"}), else its name's color in the
#' domain palette, and a feature's own GFF \code{color=} wins over each.
#' \code{\link{msaview_plot}} keys one fill scale per alignment, so the first
#' mark with a legend keys its spans and the others draw in their colors
#' without one.
#'
#' @param filter The features to draw. A named list, such as
#'   \code{list(type = "exon")}, keeps a feature whose field takes one of the
#'   values, compared as strings; an unnamed member is a field predicate as
#'   \code{\link{filter_msa_rows}} writes it, such as
#'   \code{list(field = "qual", range = c(30, NA))}, \code{NA} for an open
#'   end. A feature is drawn when it passes every test. NULL draws every
#'   feature.
#' @param fill The feature field to color the spans by, or with \code{I()}
#'   one color for every span.
#' @param label The feature field drawn inside each span.
#' @param height The spans' height in pixels, at most the row height.
#' @param band The spans' height as a fraction of the row height, above 0 and
#'   at most 1.
#' @param position \code{"overlap"} (the default) draws each span over the
#'   row, and \code{"pile"} packs overlapping spans into sub-rows.
#' @param range A palette name, or a vector of colors, for \code{fill}. A
#'   named vector colors the values it names, its names read as
#'   \code{domain}.
#' @param domain Values of \code{fill} in legend order, or a threshold
#'   scale's cuts.
#' @param title The legend's title. Default: the \code{fill} field.
#' @param color Deprecated: one color for every span, now
#'   \code{fill = I(color)}.
#' @inheritParams scale_row_color
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' calls <- data.frame(
#'   row = c("ref", "read1", "read2"), start = c(2, 6, 10), end = c(10, 6, 10),
#'   type = c("exon", "modified_base", "modified_base"),
#'   probability = c(NA, 94, 12)
#' )
#' msaview(msa = "reads.fa", gff = calls, relative_to = "ref") +
#'   scale_residue_color("jbrowse_dna", field = "letter") +
#'   geom_msa_mark(list(type = "modified_base"), fill = "probability",
#'                 type = "linear", domain_min = 0, domain_max = 100,
#'                 range = c("#0000ff", "#ff0000"), band = 1,
#'                 title = "modification %") +
#'   geom_msa_mark(list(type = "exon"), fill = I("#888888"), height = 3)
#' }
#' @export
geom_msa_mark <- function(filter = NULL, fill = NULL, label = NULL,
                          height = NULL, band = NULL, position = NULL,
                          range = NULL, domain = NULL, title = NULL,
                          type = NULL, domain_min = NULL, domain_max = NULL,
                          domain_mid = NULL, domain_quantile = NULL,
                          reverse = NULL, labels = NULL, unknown = NULL,
                          invalid = NULL, invalid_label = NULL,
                          color = NULL, missing_label = NULL) {
  if (!is.null(color)) {
    if (!is.null(fill)) {
      stop("geom_msa_mark takes fill, a field to color by or I() one color; ",
           "color is its deprecated one color, so not both")
    }
    deprecated("geom_msa_mark's color", "fill = I(color)")
    fill <- I(color)
  }
  if (!is.null(height) && !is.null(band)) {
    stop("geom_msa_mark takes height, in pixels, or band, a fraction of the ",
         "row height, not both")
  }
  scale <- color_members(range, domain, title, type, domain_min, domain_max,
                         domain_mid, domain_quantile, reverse, labels,
                         unknown, invalid, invalid_label, missing_label)
  if (is.null(fill) && length(scale) > 0) {
    stop("geom_msa_mark's scale needs a field to color by, as fill = ")
  }
  encoding <- drop_null(list(
    color = if (!is.null(fill)) {
      aesthetic_color(fill, scale, "geom_msa_mark's fill")
    },
    text = if (!is.null(label)) list(field = label)
  ))
  mark <- drop_null(list(
    mark = "features", filter = mark_filter(filter),
    encoding = if (length(encoding) > 0) encoding,
    height = if (!is.null(band)) list(band = band) else height,
    position = position
  ))
  msa_layer(append = list(marks = convert_marks(list(mark))))
}

# a named member as the test that its field takes one of its values, and an
# unnamed one as the test it writes
mark_filter <- function(filter) {
  if (is.null(filter)) return(NULL)
  filter <- as.list(filter)
  fields <- names(filter) %||% rep("", length(filter))
  unname(Map(function(field, test) {
    if (nzchar(field)) list(field = field, oneOf = test) else test
  }, fields, filter))
}

#' The residue color scale, the channel it paints and the field it reads
#'
#' Writes the viewer's \code{residues}, the part that colors the residue
#' cells and letters. Each argument left unset keeps what
#' \code{msaview(residues =)} or an earlier \code{scale_residue_color()} gave
#' it, so a layer can change the channel alone and keep the scheme.
#'
#' @param scheme A color scheme name, such as \code{"clustal"} or
#'   \code{"nucleotide"}, or a named vector of colors keyed by residue letter,
#'   such as \code{c(K = "#1f77b4", R = "#1f77b4")}, which leaves every letter
#'   it does not name uncolored. \code{msaview()}'s \code{residues} lists
#'   the schemes.
#' @param channel What the scale paints: \code{"fill"} (default) colors each
#'   cell's background, written to \code{residues$encoding$fill}, and
#'   \code{"color"} colors the letters and leaves the cells plain, written to
#'   \code{residues$encoding$color}, which lets a feature mark draw each span
#'   as a bar under the row.
#' @param field What a filled cell reads: \code{"feature"} (default) takes
#'   the color the feature mark covering the cell gives it, while a mark draws
#'   one, and \code{"letter"} keeps the residue's color and draws each feature
#'   as a bar under its row. The 11.x \code{"residue"} warns and reads as
#'   \code{"letter"}.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "p53.aln") +
#'   geom_msa_domains("p53-domains.gff") +
#'   scale_residue_color("clustal", channel = "color")
#'
#' msaview(msa = "p53.aln") +
#'   geom_msa_domains("p53-domains.gff") +
#'   scale_residue_color("clustal", field = "letter")
#'
#' msaview(msa = "p53.aln") +
#'   scale_residue_color(c(K = "#1f77b4", R = "#1f77b4", D = "#d62728"))
#' }
#' @export
scale_residue_color <- function(scheme = NULL, channel = NULL, field = NULL) {
  check_one_of(channel, "scale_residue_color's channel", c("fill", "color"))
  field <- lift_value(list(field = field), "field", "residue", "letter",
                      "scale_residue_color")$field
  check_one_of(field, "scale_residue_color's field", c("letter", "feature"))
  scale <- convert_residue_scale(scheme)
  msa_layer(update = if (!is.null(scale %||% channel %||% field)) {
    list(residues = function(props) {
      props$residues <- with_residue_channel(props$residues, scale, channel,
                                             field)
      props
    })
  })
}

# `residues` with one channel, the cells' unless only the letters' is
# written: `channel` moves it, `scale` and `field` replace its members, and a
# channel left unset keeps what it held. The letters' channel reads the
# letter whatever its field, so it keeps none.
with_residue_channel <- function(residues, scale, channel, field) {
  encoding <- residues$encoding
  held <- if (!is.null(encoding$fill) || is.null(encoding$color)) "fill"
          else "color"
  to <- channel %||% held
  record <- as.list(encoding[[held]])
  if (!is.null(scale)) record$scale <- scale
  if (!is.null(field)) record$field <- field
  if (to == "color") record$field <- NULL
  residues$encoding <- stats::setNames(
    list(if (length(record) > 0) record else empty_object()), to
  )
  residues
}

#' The viewer's chrome and cell size
#'
#' @param theme \code{"light"}, \code{"dark"}, or a list of MUI theme options
#'   merged over the JBrowse theme.
#' @param col_width,row_height Pixels per column and per row.
#' @param draw_tree Draw the phylogeny, the viewer's \code{branches$show}.
#'   FALSE leaves a gutter holding the row labels alone.
#' @param show_branch_len Draw branch lengths, the viewer's
#'   \code{branches$lengths}. FALSE draws a cladogram.
#' @param tree_area_width Width of the tree and label gutter in pixels. Unset,
#'   the gutter fits the labels and the tree.
#' @param allowed_gappyness Hide columns that are at least this percent gaps.
#' @param hide_header Leave out the viewer's toolbar.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "p53.aln") + theme_msa("dark", col_width = 14, hide_header = TRUE)
#' }
#' @export
theme_msa <- function(theme = NULL, col_width = NULL, row_height = NULL,
                      draw_tree = NULL, show_branch_len = NULL,
                      tree_area_width = NULL, allowed_gappyness = NULL,
                      hide_header = NULL) {
  msa_layer(
    set = list(
      theme = theme, colWidth = col_width, rowHeight = row_height,
      treeAreaWidth = tree_area_width,
      allowedGappyness = allowed_gappyness, hideHeader = hide_header
    ),
    update = list(
      branches.show = set_at(c("branches", "show"), draw_tree),
      branches.lengths = set_at(c("branches", "lengths"), show_branch_len)
    )
  )
}

#' The order and root of the tree
#'
#' \code{order = "ladderize"} is ggtree's \code{ladderize}, and
#' \code{root} does what treeio's \code{root} and phytools'
#' \code{midpoint.root} do to the tree before ggtree draws it. The rows of
#' the alignment follow the tips. Writes the viewer's \code{rows$tree}.
#'
#' @param order \code{"branchLength"}, \code{"input"}, \code{"ladderize"}
#'   or \code{"ladderizeReverse"}. See \code{rows} in
#'   \code{\link{msaview}}.
#' @param root \code{"midpoint"}, or the outgroup's tip names.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   coord_tree(order = "ladderize", root = "midpoint")
#' }
#' @export
coord_tree <- function(order = NULL, root = NULL) {
  msa_layer(update = list(
    rows.tree.order = set_at(c("rows", "tree", "order"),
                             check_tree_order(order)),
    rows.tree.root = set_at(c("rows", "tree", "root"),
                            convert_tree_root(root))
  ))
}

#' The span the viewer opens on
#'
#' Zooms and scrolls to a span once the alignment loads. \code{start} and
#' \code{end} alone count alignment columns; with \code{row} they count that
#' row's own residues.
#'
#' @param start,end The span, 1-based and inclusive.
#' @param row A row name, making the span residues of that row.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "p53.aln") + coord_msa(100, 288, row = "Human")
#' }
#' @export
coord_msa <- function(start, end, row = NULL) {
  msa_layer(set = list(
    region = convert_region(drop_null(list(start = start, end = end, row = row)))
  ))
}

#' Number a row's residues in a coordinate system of your own
#'
#' Says that residue 1 of \code{row} is position \code{start} of the
#' sequence \code{name}, as for a reference row cut from chrX at 146,993,531,
#' or a protein row that begins at residue 120 of its protein. With a record
#' for the row \code{\link{stat_msa_diff}} compares against, the viewer's
#' position ruler and the column axis \code{\link{msaview_plot}} draws number
#' that row's positions, skipping the columns where it has a gap, and the
#' tooltips print a position as \code{chrX:146,993,540}. Every position a
#' layer takes stays a residue of its row, counted from 1.
#'
#' The arguments are vectors, one record per element, so one call can number
#' several rows. Each call adds its records, and where several name one row
#' the last applies. The viewer's ruler is a track it leaves off by default;
#' a record does not turn it on.
#'
#' @param row Row names.
#' @param start The position of each row's first residue.
#' @param name The sequence the positions are on, printed before them. Default:
#'   the row's own name.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "reads.fa") +
#'   stat_msa_diff("reference") +
#'   coord_msa_row("reference", start = 146993531, name = "chrX")
#' }
#' @export
coord_msa_row <- function(row, start, name = NULL) {
  records <- data.frame(row = row, start = start, stringsAsFactors = FALSE)
  if (!is.null(name)) records$name <- name
  msa_layer(append = list(
    rowCoordinates = convert_row_coordinates(records)
  ))
}

#' A block of the alignment, selected
#'
#' Selects alignment columns \code{start} to \code{end} across the rows
#' \code{rows} names, or across every row without it, and draws the block as
#' a blue band. A shift-drag in the viewer replaces it, and in Shiny
#' \code{input$<output id>_selection} holds the block the reader selected.
#'
#' \code{trim = TRUE} hides every column outside the selection, the way
#' \code{allowed_gappyness} hides gappy ones. The tracks, the highlights and
#' \code{\link{msaview_plot}} draw the remaining columns, and the column
#' numbers stay the file's. The trim leaves every row in place;
#' \code{\link{msaview_save}(selection_only = TRUE)} draws the selected block
#' alone, from the first selected row to the last.
#'
#' @param start,end The columns, 1-based and inclusive.
#' @param rows A character vector of row names, or NULL for every row.
#' @param trim Hide every column outside the selection.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "p53.aln") +
#'   geom_msa_selection(100, 120, rows = c("Human", "Mouse"))
#'
#' msaview(msa = "p53.aln") + geom_msa_selection(94, 292, trim = TRUE)
#' }
#' @export
geom_msa_selection <- function(start, end, rows = NULL, trim = FALSE) {
  msa_layer(set = list(
    selection = convert_selection(
      drop_null(list(start = start, end = end, rows = rows))
    ),
    trimToSelection = if (isTRUE(trim)) TRUE
  ))
}

#' Structures the rows map onto
#'
#' Says which residue of which structure each residue of a row is, for a page
#' showing a structure beside the alignment. Takes the list of mappings
#' \code{msaview()} takes.
#'
#' @param data A list of mappings, each a list with \code{row},
#'   \code{structure} and \code{segments}.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' mapping <- list(
#'   row = "Human",
#'   structure = list(id = "1TUP", kind = "experimental", asymId = "A"),
#'   segments = list(list(rowStart = 94, rowEnd = 289,
#'                        structStart = 94, structEnd = 289))
#' )
#' msaview(msa = "p53.aln") + geom_msa_structure(list(mapping))
#' }
#' @export
geom_msa_structure <- function(data) {
  msa_layer(append = list(residueMappings = convert_residue_mappings(data)))
}

#' Extra fields per row
#'
#' Carries a table of fields per alignment row, which the channels in
#' \code{\link{scale_row_color}} read. A data frame gives one row per alignment
#' row, named by its \code{label} or \code{row} column, which is the shape a
#' ggtree \code{tibble(label = , trait = )} already has.
#'
#' @param data A data frame of fields per row, or a named list of them.
#' @param key The column naming each row. Taken from \code{label}, \code{row} or
#'   \code{name} when absent.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' lineages <- data.frame(
#'   label = c("A/duck/Anhui/1/2013", "A/chicken/Taiwan/a174/2015"),
#'   clade = c("2.3.4.4b", "2.3.2.1c")
#' )
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   geom_msa_rowdata(lineages) +
#'   scale_row_color("clade")
#' }
#' @export
geom_msa_rowdata <- function(data, key = NULL) {
  msa_layer(set = list(rowData = convert_row_data(data, key)))
}

#' Color a part by a field of the row or feature table
#'
#' Colors one of the parts the viewer always draws by a field of a table.
#' \code{"labels"} colors each tip label in the tree, \code{"rows"} washes
#' the row across the tree gutter and the alignment, and \code{"branches"}
#' colors a tree edge whose tips all share one value, which is ggtree's
#' \code{groupClade} with the group read from the table; all three read
#' \code{\link{geom_msa_rowdata}}'s table. \code{"nodes"} fills the bubble
#' on each internal node of the tree from its field \code{support}, the label
#' a Newick file writes after a node's closing paren, which is ggtree's
#' \code{geom_nodepoint(aes(color = support))}; a node with no label keeps
#' the plain bubble. \code{"features"} colors each span of every feature mark,
#' features panel and features track that names no color of its own, from
#' the features the GFF carries, where a field is an annotation property
#' (\code{accession}, \code{name}, \code{featureType}) or a GFF attribute
#' such as \code{Name} or \code{gene}. A feature carrying a GFF
#' \code{color=} attribute keeps that color. Each writes the part's
#' \code{encoding$color} (\code{rows$color} for the rows), and a later layer
#' replaces an earlier one's.
#'
#' \code{range} is a palette name, written to the scale's \code{scheme}, or a
#' vector of colors, written to its \code{range}. \code{domain} lists values
#' in legend order, each taking the \code{range} color at its index. A value
#' a \code{domain} and \code{range} of colors leave out keeps the plain mark,
#' as in ggplot2's manual scales, unless \code{unknown} names a color for it;
#' over a palette name it takes the palette's next color. Records declaring
#' the same scale and \code{title} share one scale and one legend.
#'
#' \code{type = "linear"} or \code{"log"} reads each value as a number and
#' colors it from a ramp between \code{domain_min} and \code{domain_max}, and
#' its legend is a gradient bar, which \code{\link{msaview_plot}} draws as a
#' \code{scale_fill_gradientn()}. An end left unset follows the field's
#' values, or with \code{domain_quantile} below 1 the quantile at each end.
#' \code{type = "threshold"} cuts the number line at the values \code{domain}
#' lists and colors each interval from \code{range}, which is one longer.
#' \code{type = "identity"} reads each value as the CSS color it names, for a
#' table whose producer chose the colors; its legend lists the colors
#' \code{domain} names, under the names \code{labels} gives them.
#' The viewer reports a contradiction among these, such as a
#' \code{domain_max} below \code{domain_min}, in the legend, and
#' \code{msaview_plot()} prints it as a message.
#'
#' @param field The field to read.
#' @param channel The part to color: \code{"labels"} (default),
#'   \code{"rows"}, \code{"branches"}, \code{"nodes"} or \code{"features"}.
#'   The 11.x channel names \code{"tipLabel"}, \code{"rowTint"},
#'   \code{"branch"}, \code{"nodePoint"} and \code{"featureFill"} warn and
#'   read as these, and \code{"rowLabel"} and \code{"featureLabel"} as
#'   \code{\link{geom_msa_tiplab}} and \code{\link{geom_msa_featurelab}}.
#' @param range A palette name, or a vector of colors. A named vector, such as
#'   \code{c(H5 = "#e41a1c")}, colors the values it names, its names read as
#'   \code{domain}. The palettes of an ordinal scale are \code{"hue"},
#'   \code{"set1"}, \code{"dark2"}, \code{"okabeito"} and \code{"tableau10"};
#'   the ramps of the others are \code{"viridis"} (the default),
#'   \code{"magma"}, \code{"inferno"}, \code{"cividis"}, \code{"reds"},
#'   \code{"blues"}, \code{"redblue"} and \code{"purpleorange"}. Two or more
#'   colors make a ramp of their own.
#' @param domain Field values in legend order, a threshold scale's cuts in
#'   ascending order, or the colors an identity scale's legend lists.
#' @param title The legend's title. Default: the field.
#' @param type \code{"ordinal"} (the default), \code{"linear"}, \code{"log"},
#'   \code{"threshold"} or \code{"identity"}.
#' @param domain_min,domain_max The low and the high end of a ramp. Unset, the
#'   field's lowest and highest values.
#' @param domain_mid The value a ramp's middle color marks, for a diverging
#'   ramp such as \code{"redblue"}.
#' @param domain_quantile The quantile an unset ramp end follows, from 0.5 to
#'   1. Default 1, the extremes.
#' @param reverse \code{TRUE} turns the ramp round.
#' @param labels The legend's name for each \code{domain} value of an ordinal
#'   or identity scale, or for each interval of a threshold scale, in order:
#'   the scale's \code{names}.
#' @param unknown The color of a value an ordinal \code{domain} leaves out,
#'   \code{""} for the plain mark.
#' @param invalid The color of a record with no value, or a value that is no
#'   number on a ramp. Default: grey.
#' @param invalid_label The legend's name for the records \code{invalid}
#'   colors.
#' @param missing_label Deprecated: the 11.x name of \code{invalid_label}.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   geom_msa_rowdata(lineages) +
#'   scale_row_color("clade", range = "set1") +
#'   scale_row_color("clade", channel = "rows",
#'                   range = c("2.3.4.4b" = "#e41a1c"))
#'
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   geom_msa_rowdata(lineages) +
#'   scale_row_color("year", type = "linear", range = "viridis",
#'                   domain_min = 2000, domain_max = 2024)
#'
#' msaview(msa = "genes.aln", gff = "genes.gff") +
#'   scale_row_color("gene", channel = "features", range = "set1") +
#'   geom_msa_featurelab("Name")
#'
#' msaview(msa = "model.aln", gff = "plddt.gff") +
#'   scale_row_color("plddt", channel = "features", type = "threshold",
#'                   domain = c(50, 70, 90),
#'                   range = c("#ff7d45", "#ffdb13", "#65cbf3", "#0053d6"),
#'                   labels = c("Very low", "Low", "Confident", "Very high"))
#'
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   geom_msa_rowdata(lineages) +
#'   geom_msa_tiplab("strain") +
#'   scale_row_color("support", channel = "nodes", type = "threshold",
#'                   domain = c(70, 95),
#'                   range = c("#d7191c", "#fdae61", "#1a9641"))
#'
#' msaview(msa = "brca1.aln", gff = "clinvar.gff") +
#'   scale_row_color("color", channel = "features", type = "identity",
#'                   domain = c("#d7191c", "#2c7bb6"),
#'                   labels = c("pathogenic", "benign"), title = "ClinVar")
#' }
#' @export
scale_row_color <- function(field, channel = "labels", range = NULL,
                            domain = NULL, title = NULL, type = NULL,
                            domain_min = NULL, domain_max = NULL,
                            domain_mid = NULL, domain_quantile = NULL,
                            reverse = NULL, labels = NULL, unknown = NULL,
                            invalid = NULL, invalid_label = NULL,
                            missing_label = NULL) {
  if (channel %in% names(text_paths)) {
    deprecated(paste0("scale_row_color(channel = \"", channel, "\")"),
               text_paths[[channel]]$layer)
    text_layer(field, channel)
  } else {
    if (channel %in% names(legacy_parts)) {
      deprecated(paste0("scale_row_color(channel = \"", channel, "\")"),
                 paste0("channel = \"", legacy_parts[[channel]], "\""))
      channel <- legacy_parts[[channel]]
    }
    check_one_of(channel, "scale_row_color's channel", names(part_paths))
    color <- convert_color(
      c(list(field = field),
        color_members(range, domain, title, type, domain_min, domain_max,
                      domain_mid, domain_quantile, reverse, labels, unknown,
                      invalid, invalid_label, missing_label)),
      paste0("the ", channel, "' color")
    )
    path <- part_paths[[channel]]
    msa_layer(update = stats::setNames(list(set_at(path, color)),
                                       paste(path, collapse = ".")))
  }
}

# where each part's color lives, and the part each 11.x channel became
part_paths <- list(
  labels = c("labels", "encoding", "color"),
  rows = c("rows", "color"),
  branches = c("branches", "encoding", "color"),
  nodes = c("nodes", "encoding", "color"),
  features = c("encoding", "color")
)

legacy_parts <- c(tipLabel = "labels", rowTint = "rows", branch = "branches",
                  nodePoint = "nodes", featureFill = "features")

# the text a tip label and a feature span print, and the layer writing each
text_paths <- list(
  rowLabel = list(path = c("labels", "encoding", "text"),
                  layer = "geom_msa_tiplab()"),
  featureLabel = list(path = c("encoding", "text"),
                      layer = "geom_msa_featurelab()")
)

text_layer <- function(field, channel) {
  path <- text_paths[[channel]]$path
  msa_layer(update = stats::setNames(
    list(set_at(path, convert_text_channel(list(field = field), channel))),
    paste(path, collapse = ".")
  ))
}

#' Color each node point by its support
#'
#' Fills the bubble on each internal node of the tree from the node's support
#' value, the label a Newick file writes after its closing paren: \code{95}
#' and \code{80} in \code{((A,B)95,(C,D)80);}. This is ggtree's
#' \code{geom_nodepoint(aes(color = support))}, and
#' \code{\link{scale_row_color}(channel = "nodes")} with the field
#' \code{support}, written to the viewer's \code{nodes$encoding$color}. The
#' viewer reads each label as a string, so a threshold scale bands bootstrap
#' percentages and an ordinal scale colors named clades. A node with no label
#' keeps the plain bubble. \code{\link{msaview_plot}} draws a point on each
#' node the scale colors.
#'
#' @param field The node field to read. The viewer holds one, \code{support}.
#' @inheritParams scale_row_color
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln", tree = "h5_bootstrap.nh") +
#'   geom_msa_nodepoint(type = "threshold", domain = c(70, 95),
#'                      range = c("#d7191c", "#fdae61", "#1a9641"),
#'                      labels = c("< 70", "70-95", ">= 95"),
#'                      title = "bootstrap")
#' }
#' @export
geom_msa_nodepoint <- function(field = "support", range = NULL, domain = NULL,
                               title = NULL, type = NULL, domain_min = NULL,
                               domain_max = NULL, domain_mid = NULL,
                               domain_quantile = NULL, reverse = NULL,
                               labels = NULL, unknown = NULL, invalid = NULL,
                               invalid_label = NULL, missing_label = NULL) {
  scale_row_color(field, "nodes", range, domain, title, type, domain_min,
                  domain_max, domain_mid, domain_quantile, reverse, labels,
                  unknown, invalid, invalid_label, missing_label)
}

#' Print a field of the row table as each tip label
#'
#' Prints the \code{\link{geom_msa_rowdata}} field \code{field} as each tip's
#' label in the tree, so a tree keyed by accession shows strain names. A row
#' with no value in the field prints its row name. This is ggtree's
#' \code{geom_tiplab(aes(label = field))}, written to the viewer's
#' \code{labels$encoding$text}. The tree area fits the labels it prints, and
#' \code{\link{msaview_plot}} names the rows with them.
#'
#' @param field The field to print.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   geom_msa_rowdata(data.frame(label = accessions, strain = strains)) +
#'   geom_msa_tiplab("strain")
#' }
#' @export
geom_msa_tiplab <- function(field) {
  text_layer(field, "rowLabel")
}

#' Print a field of the features inside each span
#'
#' Prints a field of the features the GFF carries inside each span of every
#' feature mark, features panel and features track that names no label of
#' its own, where the text fits: an annotation property (\code{name},
#' \code{accession}, \code{featureType}) or a GFF attribute such as
#' \code{Name} or \code{gene}. Written to the viewer's top-level
#' \code{encoding$text}, the text \code{\link{scale_row_color}(channel =
#' "features")} colors the spans beside.
#'
#' @param field The feature field to print.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "mito.afa", gff = "mito-genes.gff") +
#'   scale_row_color("complex", channel = "features", range = "set1") +
#'   geom_msa_featurelab("Name")
#' }
#' @export
geom_msa_featurelab <- function(field) {
  text_layer(field, "featureLabel")
}

# A layer function's scale arguments as the color object: `scale` and
# `legend`, spelt as Vega-Lite and jbrowse-components spell them. A named
# `range`, ggplot2's `values = c(a = "red")`, gives the names as `domain`. One
# unnamed string that is not a color is a palette or ramp name, written to
# `scale$scheme`; colors go to `scale$range`, an array at any length. An
# ordinal scale of colors over a `domain` leaves a value the domain does not
# list the plain mark, as ggplot2's manual scales leave it `na.value`, unless
# `unknown` names a color for it.
color_members <- function(range = NULL, domain = NULL, title = NULL,
                          type = NULL, domain_min = NULL, domain_max = NULL,
                          domain_mid = NULL, domain_quantile = NULL,
                          reverse = NULL, labels = NULL, unknown = NULL,
                          invalid = NULL, invalid_label = NULL,
                          missing_label = NULL) {
  check_scale_type(type)
  invalid_label <- invalid_label %||%
    deprecated_arg(missing_label, "missing_label", "invalid_label")
  named <- !is.null(names(range))
  if (named) {
    domain <- domain %||% names(range)
    range <- unname(as.character(unlist(range)))
  }
  # a named single string is one value's color, or a palette name that was
  # taken from a named vector of them
  scheme <- is.character(range) && length(range) == 1 &&
    !grepl("^#|\\(", range) &&
    !(named && tolower(range) %in% c(css_color_names, grDevices::colors()))
  manual <- !is.null(range) && !scheme && !is.null(domain) &&
    (is.null(type) || identical(type, "ordinal"))
  scale <- drop_null(list(
    type = type,
    domain = if (!is.null(domain)) I(scale_domain(domain)),
    range = if (!is.null(range) && !scheme) I(as.character(range)),
    scheme = if (scheme) range,
    domainMin = domain_min, domainMax = domain_max, domainMid = domain_mid,
    domainQuantile = domain_quantile, reverse = reverse,
    names = if (!is.null(labels)) I(as.character(labels)),
    unknown = unknown %||% if (manual) "",
    invalid = invalid
  ))
  legend <- drop_null(list(title = title, invalid = invalid_label))
  drop_null(list(
    scale = if (length(scale) > 0) scale,
    legend = if (length(legend) > 0) legend
  ))
}

# A geom's aesthetic argument as its `encoding.color`: a field name read
# through `scale`, as inside ggplot2's aes(), or with I() one color, as
# ggplot2 reads I()
aesthetic_color <- function(x, scale, what) {
  if (inherits(x, "AsIs")) {
    if (length(scale) > 0) {
      stop(what, " is one color with I(), which takes no scale arguments")
    }
    list(value = as.character(unclass(x)))
  } else {
    c(list(field = x), scale)
  }
}

# A bar's or a point's value scale as `{scale: {type, domainMin, domainMax,
# domainQuantile}}`, NULL when no argument sets a member
value_scale <- function(domain_min = NULL, domain_max = NULL,
                        domain_quantile = NULL, log = NULL) {
  scale <- drop_null(list(
    type = if (isTRUE(log)) "log",
    domainMin = domain_min, domainMax = domain_max,
    domainQuantile = domain_quantile
  ))
  if (length(scale) > 0) list(scale = scale)
}

#' A column of colored cells beside the tree
#'
#' Draws one cell per alignment row between the tree and the alignment, colored
#' by a field of \code{\link{geom_msa_rowdata}}'s table, which is ggtree's
#' \code{gheatmap}: the viewer's \code{rect} row panel. Eight of these make
#' the tip-aligned matrix a surveillance figure puts beside its phylogeny.
#'
#' The scale takes the arguments \code{\link{scale_row_color}} takes, so a
#' numeric field such as a collection year draws on a ramp with
#' \code{type = "linear"}. Rects declaring the same scale and \code{title},
#' such as eight segment columns over one set of lineage colors, share one
#' scale over every value their fields take, and one legend.
#'
#' @param field The field to color by.
#' @param range A palette name, or a vector of colors. A named vector, such as
#'   \code{c(H5 = "#e41a1c")}, colors the values it names, its names read as
#'   \code{domain}.
#' @param width The column's width in pixels. Default: the row height.
#' @param name The name drawn above the column. Default: the field.
#' @param header Deprecated: the 11.x name of \code{name}.
#' @inheritParams scale_row_color
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   geom_msa_rowdata(segments) +
#'   geom_msa_strip("HA", range = "set1", width = 12) +
#'   geom_msa_strip("NA", name = "NA segment") +
#'   geom_msa_strip("year", type = "linear", range = "viridis")
#' }
#' @export
geom_msa_strip <- function(field, range = NULL, width = NULL,
                           name = NULL, title = NULL, domain = NULL,
                           type = NULL, domain_min = NULL, domain_max = NULL,
                           domain_mid = NULL, domain_quantile = NULL,
                           reverse = NULL, labels = NULL, unknown = NULL,
                           invalid = NULL, invalid_label = NULL,
                           header = NULL, missing_label = NULL) {
  if (is.null(field)) stop("geom_msa_strip needs a field to color by")
  panel <- c(
    list(
      mark = "rect",
      encoding = list(
        color = c(list(field = field), color_members(
          range, domain, title, type, domain_min, domain_max, domain_mid,
          domain_quantile, reverse, labels, unknown, invalid, invalid_label,
          missing_label
        ))
      )
    ),
    drop_null(list(width = width, name = panel_name(name, header)))
  )
  msa_layer(append = list(rowPanels = convert_row_panels(list(panel))))
}

# a panel's `name`, or the 11.x `header` it was
panel_name <- function(name, header) {
  name %||% deprecated_arg(header, "header", "name")
}

#' A column of gene arrows beside the tree
#'
#' Draws the spans a GFF carries in a panel of their own, one row per
#' alignment row, as arrows where a feature has a strand.
#' \code{coordinates = "alignment"} draws them in the alignment's columns;
#' \code{coordinates = "sequence"} draws each row in its own residue
#' positions on one linear scale, so a genome with no alignment has an x.
#' With \code{align} the rows shift so that the named gene starts at one x,
#' which is gggenes' \code{make_alignment_dummies}, and a row carrying no
#' such gene keeps its own origin.
#'
#' \code{fill} and \code{label} name fields of the features: an
#' \code{Annotation} field (\code{name}, \code{accession},
#' \code{featureType}) or a GFF attribute of column 9, such as \code{Name}.
#' \code{fill} colors each arrow's body, as ggplot2 and gggenes'
#' \code{fill} aesthetic does, or with \code{I()} paints every arrow one
#' color, and \code{label} is drawn inside it. Without \code{fill} the spans
#' take the colors the alignment's overlay gives them. The \code{fill} scale
#' takes the arguments \code{\link{scale_row_color}} takes.
#'
#' @param coordinates \code{"sequence"} (default) or \code{"alignment"}.
#' @param fill The feature field to fill the spans by, or with \code{I()} one
#'   color.
#' @param label The feature field drawn inside each span.
#' @param range A palette name, or a vector of colors, for \code{fill}. A
#'   named vector colors the values it names, its names read as
#'   \code{domain}.
#' @param align A gene name to line the rows up on.
#' @param width The column's width in pixels. Default: 200.
#' @param name The name drawn above the column.
#' @param domain Values of \code{fill} in legend order, or a threshold
#'   scale's cuts.
#' @param title The legend's title. Default: the \code{fill} field.
#' @param position How overlapping features share a row's height:
#'   \code{"pile"} (the default) packs them into lanes, and
#'   \code{"strandpile"} puts forward features above reverse ones.
#' @param x,header Deprecated: the 11.x names of \code{coordinates}
#'   (\code{"position"} reads as \code{"sequence"} and \code{"column"} as
#'   \code{"alignment"}) and \code{name}.
#' @inheritParams scale_row_color
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(tree = "marker.nh", gff = "neighborhoods.gff") +
#'   geom_msa_features(fill = "Name", label = "Name", align = "genE",
#'                     width = 320, name = "neighborhood")
#' }
#' @export
geom_msa_features <- function(coordinates = NULL, fill = NULL, label = NULL,
                              range = NULL, align = NULL, width = NULL,
                              name = NULL, domain = NULL, title = NULL,
                              position = NULL, type = NULL,
                              domain_min = NULL, domain_max = NULL,
                              domain_mid = NULL, domain_quantile = NULL,
                              reverse = NULL, labels = NULL, unknown = NULL,
                              invalid = NULL, invalid_label = NULL,
                              x = NULL, header = NULL, missing_label = NULL) {
  scale <- color_members(range, domain, title, type, domain_min, domain_max,
                         domain_mid, domain_quantile, reverse, labels,
                         unknown, invalid, invalid_label, missing_label)
  encoding <- drop_null(list(
    color = if (!is.null(fill)) {
      aesthetic_color(fill, scale, "geom_msa_features' fill")
    },
    text = if (!is.null(label)) list(field = label)
  ))
  panel <- drop_null(list(
    mark = "features", coordinates = coordinates, x = x,
    encoding = if (length(encoding) > 0) encoding,
    transform = if (!is.null(align)) list(list(type = "align", on = align)),
    width = width, name = panel_name(name, header), position = position
  ))
  msa_layer(append = list(rowPanels = convert_row_panels(list(panel))))
}

#' A bar or a dot per row beside the tree
#'
#' Draws a numeric \code{\link{geom_msa_rowdata}} field in a panel between the
#' tree and the alignment, a bar per row from 0 to its value, or a dot at its
#' value, which is ggtree's \code{geom_facet} with \code{geom_col} or
#' \code{geom_point}. The value runs along the panel's width, and an axis
#' above the panel, titled by \code{name}, labels it. A row with no number in
#' the field draws no mark.
#'
#' Each end of the value scale is \code{domain_min} or \code{domain_max}
#' where given, and otherwise follows the field's values, clipped at
#' \code{domain_quantile}. A bar panel with an end unset takes 0 into its
#' scale, so its bars start at 0. \code{log = TRUE} spaces the values by
#' orders of magnitude, reads only the positive ones, and draws each bar from
#' the scale's low end.
#'
#' \code{fill} on a bar panel, or \code{color} on a point panel, names a field
#' each mark is colored by, as inside ggplot2's \code{aes()}: the same field,
#' or another, such as a host. Both write the panel's \code{encoding$color}.
#' Its scale takes the arguments \code{\link{scale_row_color}} takes, apart
#' from the ends, which set the value scale here, so a color ramp follows the
#' field's values. Panels and encodings declaring the same scale and title
#' list one legend. Without a color field the marks draw grey.
#'
#' @param x The numeric field to draw.
#' @param fill,color The field to color each bar or dot by.
#' @param width The panel's width in pixels. Default: 80.
#' @param name The axis title drawn above the panel. Default: \code{x}.
#' @param domain_min,domain_max The ends of the value scale. Unset, they
#'   follow the field's values.
#' @param domain_quantile The quantile an unset end of the value scale
#'   follows, from 0.5 to 1. Default 1, the extremes.
#' @param log \code{TRUE} draws the values on a log scale.
#' @param range The colors or palette name of the color scale, as
#'   \code{\link{scale_row_color}} takes them.
#' @param domain Values of the color field in legend order, or a threshold
#'   scale's cuts.
#' @param title The color legend's title. Default: the color field.
#' @param size A dot's diameter in pixels, at most the row height, written to
#'   \code{encoding$size}. Default: 6.
#' @param header Deprecated: the 11.x name of \code{name}.
#' @inheritParams scale_row_color
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' isolates <- data.frame(label = c("A", "B", "C"),
#'                        genome_length = c(29903, 30119, 29751),
#'                        year = c(2019, 2020, 2021),
#'                        host = c("bat", "human", "pangolin"))
#' msaview(msa = "cov.aln", tree = "cov.nh") +
#'   geom_msa_rowdata(isolates) +
#'   geom_msa_bar("genome_length", fill = "host", range = "dark2",
#'                name = "genome (bp)") +
#'   geom_msa_point("year", size = 5)
#' }
#' @export
geom_msa_bar <- function(x, fill = NULL, width = NULL, name = NULL,
                         domain_min = NULL, domain_max = NULL,
                         domain_quantile = NULL, log = NULL, range = NULL,
                         domain = NULL, title = NULL, type = NULL,
                         domain_mid = NULL, reverse = NULL, labels = NULL,
                         unknown = NULL, invalid = NULL,
                         invalid_label = NULL, header = NULL,
                         missing_label = NULL) {
  value_panel(
    "bar", x, fill,
    value_scale(domain_min, domain_max, domain_quantile, log),
    color_members(range, domain, title, type, domain_mid = domain_mid,
                  reverse = reverse, labels = labels, unknown = unknown,
                  invalid = invalid, invalid_label = invalid_label,
                  missing_label = missing_label),
    width = width, name = panel_name(name, header)
  )
}

#' @rdname geom_msa_bar
#' @export
geom_msa_point <- function(x, color = NULL, size = NULL, width = NULL,
                           name = NULL, domain_min = NULL,
                           domain_max = NULL, domain_quantile = NULL,
                           log = NULL, range = NULL, domain = NULL,
                           title = NULL, type = NULL, domain_mid = NULL,
                           reverse = NULL, labels = NULL, unknown = NULL,
                           invalid = NULL, invalid_label = NULL,
                           header = NULL, missing_label = NULL) {
  value_panel(
    "point", x, color,
    value_scale(domain_min, domain_max, domain_quantile, log),
    color_members(range, domain, title, type, domain_mid = domain_mid,
                  reverse = reverse, labels = labels, unknown = unknown,
                  invalid = invalid, invalid_label = invalid_label,
                  missing_label = missing_label),
    width = width, name = panel_name(name, header), size = size
  )
}

#' A field printed beside each row
#'
#' Prints a \code{\link{geom_msa_rowdata}} field in a panel between the tree
#' and the alignment, cut in the middle where it runs longer than the panel,
#' which is ggtree's \code{geom_facet} with \code{geom_text}. \code{color}
#' names a field each text is colored by, as inside ggplot2's \code{aes()},
#' through a scale that takes the arguments \code{\link{scale_row_color}}
#' takes; under \code{type = "identity"} each text draws in the color its
#' field names. Without \code{color} the text draws in the theme's text color.
#'
#' @param field The field to print.
#' @param color The field to color each text by.
#' @param width The panel's width in pixels. Default: 80.
#' @param name The name drawn above the panel. Default: \code{field}.
#' @param range The colors or palette name of the color scale, as
#'   \code{\link{scale_row_color}} takes them.
#' @param domain Values of \code{color} in legend order, or a threshold
#'   scale's cuts.
#' @param title The color legend's title. Default: the \code{color} field.
#' @param header Deprecated: the 11.x name of \code{name}.
#' @inheritParams scale_row_color
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln", tree = "h5.nh") +
#'   geom_msa_rowdata(lineages) +
#'   geom_msa_text("clade", color = "clade", range = "set1", width = 70)
#' }
#' @export
geom_msa_text <- function(field, color = NULL, width = NULL, name = NULL,
                          range = NULL, domain = NULL, title = NULL,
                          type = NULL, domain_min = NULL, domain_max = NULL,
                          domain_mid = NULL, domain_quantile = NULL,
                          reverse = NULL, labels = NULL, unknown = NULL,
                          invalid = NULL, invalid_label = NULL,
                          header = NULL, missing_label = NULL) {
  value_panel(
    "text", field, color, NULL,
    color_members(range, domain, title, type, domain_min, domain_max,
                  domain_mid, domain_quantile, reverse, labels, unknown,
                  invalid, invalid_label, missing_label),
    width = width, name = panel_name(name, header)
  )
}

# A bar, point or text panel: the field it reads, as `encoding.x` with its
# value scale or as `encoding.text`, `encoding.color` over `color_field`
# where one is named, and a point's `encoding.size`
value_panel <- function(mark, field, color_field, scale, color_scale,
                        width = NULL, name = NULL, size = NULL) {
  if (is.null(field)) {
    stop("a ", mark, " panel needs a field to draw")
  }
  if (is.null(color_field) && length(color_scale) > 0) {
    stop("a ", mark, " panel's color scale needs a field to color by, as ",
         if (mark == "bar") "fill" else "color", " = ")
  }
  read <- c(list(field = field), scale)
  encoding <- drop_null(list(
    x = if (mark != "text") read,
    text = if (mark == "text") read,
    color = if (!is.null(color_field)) c(list(field = color_field), color_scale),
    size = if (!is.null(size)) list(value = size)
  ))
  panel <- drop_null(list(mark = mark, encoding = encoding, width = width,
                          name = name))
  msa_layer(append = list(rowPanels = convert_row_panels(list(panel))))
}

#' Draw each row as its differences from one row
#'
#' Every other row draws as its differences from \code{row}, with matching
#' residues as \code{.}, the reading aid comparative papers use. A gap
#' matching the row's gap keeps its \code{-}, so a row spanning the gap
#' reads apart from one that does not reach it.
#'
#' @param row The row to compare against.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "p53.aln") + stat_msa_diff("Human")
#' }
#' @export
stat_msa_diff <- function(row) {
  msa_layer(set = list(relativeTo = sanitize_names_or_null(row)))
}

#' Keep the rows whose field passes a test
#'
#' Keeps the rows whose \code{\link{geom_msa_rowdata}} field passes a test,
#' which is dplyr's \code{filter} over the row table: it takes one of
#' \code{values}, none of \code{exclude}, or equals \code{equal}, lies within the bounds or in
#' \code{range}, or is present or missing as \code{valid} says. These are the
#' members of the field predicate the viewer's \code{rows$filter} holds. Each
#' call adds a test, and a row stays when it passes every one, the tests of
#' one call included. A row with no value for the field fails every test but
#' \code{valid = FALSE}. With a tree, the viewer prunes the tree to the tips
#' it keeps.
#'
#' A filter keeping no row is not applied, and the viewer's header warns.
#'
#' @param field The field to test.
#' @param values The values to keep, the predicate's \code{oneOf}. A number
#'   compares as a number, so \code{2015} matches \code{"2015.0"}, and text
#'   as text.
#' @param range The lowest and highest value to keep, inclusive, written to the
#'   predicate as \code{gte} and \code{lte}. \code{NA} leaves an end open, as
#'   \code{c(2010, NA)}.
#' @param equal The one value to keep.
#' @param lt,lte,gt,gte Bounds the value, read as a number, lies below, at
#'   or below, above, or at or above.
#' @param valid \code{TRUE} keeps the rows with a value for the field,
#'   \code{FALSE} the rows with none.
#' @param missing Deprecated: \code{missing = TRUE} is \code{valid = FALSE}.
#' @param exclude The values to leave out, the predicate's \code{noneOf}. A row
#'   with no value for the field passes.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln") +
#'   geom_msa_rowdata(isolates) +
#'   filter_msa_rows("host", exclude = "human") +
#'   filter_msa_rows("host", values = c("duck", "goose")) +
#'   filter_msa_rows("year", gte = 2010, lt = 2020)
#'
#' msaview(msa = "h5.aln") +
#'   geom_msa_rowdata(isolates) +
#'   filter_msa_rows("year", valid = FALSE)
#' }
#' @export
filter_msa_rows <- function(field, values = NULL, range = NULL, equal = NULL,
                            lt = NULL, lte = NULL, gt = NULL, gte = NULL,
                            valid = NULL, missing = NULL, exclude = NULL) {
  valid <- valid %||%
    if (!is.null(deprecated_arg(missing, "missing", "valid = !missing"))) {
      !isTRUE(missing)
    }
  test <- convert_data_filter(drop_null(list(
    field = field, equal = equal, oneOf = values, noneOf = exclude, lt = lt, lte = lte,
    gt = gt, gte = gte, range = range, valid = valid
  )))
  msa_layer(update = list(rows.filter = append_at(c("rows", "filter"),
                                                  list(test))))
}

#' Order the rows by their fields
#'
#' Orders the rows by \code{\link{geom_msa_rowdata}} fields, the first
#' field first and each further one ordering the rows the ones before it leave
#' tied, which is dplyr's \code{arrange}. Wrap a field in \code{desc()} to
#' sort it descending, or give \code{order}. Values sort in natural order:
#' numbers by value, and digit runs by magnitude, so \code{2.3.2.1a} sorts
#' before \code{2.3.4.4b}. Rows with no value sort last. Writes the viewer's
#' \code{rows$sort}.
#'
#' A tree sets the row order, so with a tree the viewer leaves the rows in
#' the tree's order and its header warns. A later \code{arrange_msa_rows()}
#' replaces an earlier one.
#'
#' @param ... Field names, each a string, a character vector of them, or
#'   \code{desc(field)}. \code{desc()} is read from the call, so dplyr's need
#'   not be attached.
#' @param order \code{"ascending"} or \code{"descending"}, one for every
#'   field or one per field. It replaces what \code{desc()} says.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "h5.aln") +
#'   geom_msa_rowdata(isolates) +
#'   arrange_msa_rows("host", desc("year"))
#'
#' msaview(msa = "h5.aln") +
#'   geom_msa_rowdata(isolates) +
#'   arrange_msa_rows("year", order = "descending")
#' }
#' @export
arrange_msa_rows <- function(..., order = NULL) {
  env <- parent.frame()
  keys <- unlist(lapply(as.list(substitute(list(...)))[-1], function(e) {
    descending <- is.call(e) &&
      utils::tail(as.character(e[[1]]), 1) == "desc"
    fields <- eval(if (descending) e[[2]] else e, env)
    if (!is.character(fields)) {
      stop("arrange_msa_rows takes field names as strings, got ",
           deparse(e), call. = FALSE)
    }
    lapply(fields, function(field) {
      list(field = field, order = if (descending) "descending")
    })
  }), recursive = FALSE)
  if (length(keys) == 0) {
    stop("arrange_msa_rows needs a field to sort by")
  }
  if (!is.null(order)) {
    if (!length(order) %in% c(1, length(keys))) {
      stop("arrange_msa_rows takes one order, or one per field (",
           length(keys), "), got ", length(order))
    }
    order <- rep_len(order, length(keys))
    keys <- Map(function(key, o) c(key["field"], order = o), keys, order)
  }
  msa_layer(update = list(rows.sort = set_at(
    c("rows", "sort"),
    unname(lapply(keys, function(key) convert_row_sort(drop_null(key))))
  )))
}

#' Band the rows by a field
#'
#' Stacks the rows in bands by a \code{\link{geom_msa_rowdata}} field, each
#' labeled with its value in the gutter the \code{"bracket"} clade mark
#' draws in, which is the row axis of ggplot2's \code{facet_grid}. The values
#' \code{sort} lists come first, then the others in natural order, and the
#' rows with no value last, under no label. \code{\link{msaview_plot}}
#' draws each band's bracket and label.
#'
#' With a tree the rows stay in the tree's order, and a band is labeled only
#' where its rows are one clade of the tree.
#'
#' @param field The field to band by.
#' @param sort Values whose bands come first, in that order.
#' @return A layer to add to a viewer with \code{+}.
#'
#' @examples
#' \dontrun{
#' msaview(msa = "kinases.aln") +
#'   geom_msa_rowdata(groups) +
#'   facet_msa_rows("group", sort = c("TK", "TKL"))
#' }
#' @export
facet_msa_rows <- function(field, sort = NULL) {
  msa_layer(set = list(
    facet = convert_row_facet(drop_null(list(field = field, sort = sort)))
  ))
}
