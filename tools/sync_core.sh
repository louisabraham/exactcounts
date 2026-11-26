#!/bin/sh
# Copy the C++ core (core/exactcounts/*.hpp) into the Python and R packages:
# each package must contain it to build from its own source archive.
# --check: fail if a copy differs from core/.
cd "$(dirname "$0")/.." || exit 1
SRC=core/exactcounts
for DST in python/src/core/exactcounts R/ExactCounts/src/exactcounts; do
  if [ "$1" = "--check" ]; then
    diff -rq "$SRC" "$DST" >/dev/null || { echo "$DST differs from $SRC: run tools/sync_core.sh"; exit 1; }
  else
    rm -rf "$DST" && mkdir -p "$DST" && cp "$SRC"/*.hpp "$DST"/
  fi
done
