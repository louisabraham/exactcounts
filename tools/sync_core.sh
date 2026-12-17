#!/bin/sh
# Copy the C++ core (core/exactcounts/*.hpp) into the Python and R packages:
# each package must contain it to build from its own source archive. Also copy
# the reference cases (core/tests/reference_cases.json) that the tests of both
# packages read.
# --check: fail if a copy differs from core/.
cd "$(dirname "$0")/.." || exit 1
SRC=core/exactcounts
REF=core/tests/reference_cases.json
for DST in python/src/core/exactcounts R/ExactCounts/src/exactcounts; do
  if [ "$1" = "--check" ]; then
    diff -rq "$SRC" "$DST" >/dev/null || { echo "$DST differs from $SRC: run tools/sync_core.sh"; exit 1; }
  else
    rm -rf "$DST" && mkdir -p "$DST" && cp "$SRC"/*.hpp "$DST"/
  fi
done
for DST in python/tests R/ExactCounts/tests/testthat; do
  if [ "$1" = "--check" ]; then
    cmp -s "$REF" "$DST/reference_cases.json" || { echo "$DST/reference_cases.json differs from $REF: run tools/sync_core.sh"; exit 1; }
  else
    cp "$REF" "$DST"/
  fi
done
