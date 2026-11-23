#!/bin/sh
# Copy the C++ core into the Python and R packages (each package must
# contain it to build from its own source archive). --check: fail if a copy
# differs from core/fastmultinomial.hpp.
cd "$(dirname "$0")/.." || exit 1
SRC=core/fastmultinomial.hpp
for DST in python/src/core/fastmultinomial.hpp R/FastMultinomial/src/fastmultinomial.h; do
  if [ "$1" = "--check" ]; then
    cmp -s "$SRC" "$DST" || { echo "$DST differs from $SRC: run tools/sync_core.sh"; exit 1; }
  else
    mkdir -p "$(dirname "$DST")" && cp "$SRC" "$DST"
  fi
done
