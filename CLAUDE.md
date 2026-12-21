# ggmsaview

An R package that draws react-msaview's `MSAViewer` as an htmlwidget and as a
ggplot2 figure. The viewer and its model are committed bundles that
`scripts/build-js.mjs` builds from a react-msaview checkout.

- **Read `inst/schema/MSAViewerProps.md` before writing a `msaview()` argument
  or a layer.** It lists every prop the bundled viewer takes, with its type,
  default and doc. An argument is its prop in snake_case (`column_tracks` is
  `columnTracks`), a `list()` argument takes the prop's JSON shape, and each
  `geom_msa_*`, `scale_*`, `coord_*` and `theme_msa()` layer writes into one of
  these props. `MSAViewerProps.schema.json` beside it validates the props as
  JSON.
- `scripts/build-js.mjs` rewrites `inst/schema/` with the bundles, from the same
  react-msaview commit, so an edit made by hand is lost at the next build.
- `.github/workflows/update-deps.yml` rebuilds `inst/` daily, on
  `workflow_dispatch` and on a `dependency-released` dispatch:
  `scripts/update-deps.sh` clones the latest `v*` tag of GMOD/JBrowseMSA, builds
  it and runs `build-js.mjs` against it (give a version to take that one), then
  the NAMESPACE, gallery and R CMD check steps of `check.yml` gate a commit of
  `inst/` to main. `check.yml`'s `bundle` job rebuilds the commit
  `inst/msaviewer-props.json` names and fails on any diff to `inst/`.
