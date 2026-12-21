#!/usr/bin/env bash
# Rebuilds the bundled viewer from the latest react-msaview release when
# inst/ was built from an older one: clones GMOD/JBrowseMSA at that release's
# tag, runs `pnpm install && pnpm build` there, then scripts/build-js.mjs
# against it. Give a version (13.5.0) to take that one. Prints
# `react-msaview old -> new` when it rebuilt and nothing when inst/ is current.
# $MSA_REPO overrides the clone source, $MSA_DIR the clone's directory.
set -euo pipefail
cd "$(dirname "$0")/.."

repo=${MSA_REPO:-https://github.com/GMOD/JBrowseMSA.git}
want=${1:-}

# the version inst/ was built from; a development build, 13.5.0.9000, is past
# its release, so it counts as 13.5.0
current=$(node -p "require('./inst/msaviewer-props.json').version.replace(/\.9000\$/, '')")

if [ -z "$want" ]; then
  want=$(git ls-remote --tags --refs "$repo" 'v*' |
    sed -n 's|.*refs/tags/v\([0-9][0-9]*\.[0-9][0-9]*\.[0-9][0-9]*\)$|\1|p' |
    sort -V | tail -n 1)
fi
[ -n "$want" ] || { echo "no release tag found at $repo" >&2; exit 1; }

newest=$(printf '%s\n%s\n' "$current" "$want" | sort -V | tail -n 1)
if [ "$current" = "$want" ] || { [ -z "${1:-}" ] && [ "$newest" = "$current" ]; }; then
  echo "inst/ is built from react-msaview $current, latest is $want" >&2
  exit 0
fi

dir=${MSA_DIR:-$(mktemp -d)/react-msaview}
rm -rf "$dir"
git clone --quiet --depth 1 --branch "v$want" "$repo" "$dir" >&2
(cd "$dir" && pnpm install --frozen-lockfile >&2 && pnpm build >&2)
JBROWSEMSA=$dir node scripts/build-js.mjs >&2
echo "react-msaview $current -> $want"
