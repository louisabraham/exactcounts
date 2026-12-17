#!/bin/sh
# Builds the web page into web/dist/: the C++ core compiled to WebAssembly
# (em++, embind), and the static files of the page.
#
#   web/build.sh           build
#   web/build.sh --debug   build with -O1 and assertions (slower, clearer errors)
#
# Needs emscripten (em++) and node.
set -eu
cd "$(dirname "$0")"
OUT=dist

# emscripten runs node; use the node of the PATH if the one of its
# configuration does not start
if [ -z "${EM_NODE_JS:-}" ] && command -v node >/dev/null 2>&1; then
  EM_NODE_JS=$(command -v node)
  export EM_NODE_JS
fi

OPT="-O3"
EXTRA=""
if [ "${1:-}" = "--debug" ]; then
  OPT="-O1"
  EXTRA="-sASSERTIONS=2"
fi

rm -rf "$OUT"
mkdir -p "$OUT"

# -fwasm-exceptions: the core uses C++ exceptions (time limits, memory limits).
# No threads. Memory: starts at 32 MB, grows up to 2 GB; when it cannot grow,
# operator new throws std::bad_alloc, which the core and the bindings catch.
# -Wno-ignored-pragmas: '#pragma float_control' of ordered.hpp has no effect in
# WebAssembly, which has no fused multiply-add.
# shellcheck disable=SC2086
em++ -std=c++17 $OPT -fwasm-exceptions -Wall -Wextra -Wno-ignored-pragmas \
  -I ../core src/bindings.cpp -lembind \
  -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=createExactCountsModule \
  -sENVIRONMENT=web,worker,node \
  -sALLOW_MEMORY_GROWTH=1 -sINITIAL_MEMORY=32MB -sMAXIMUM_MEMORY=2GB -sABORTING_MALLOC=0 \
  -sSTACK_SIZE=4MB -sFILESYSTEM=0 -sDYNAMIC_EXECUTION=0 \
  $EXTRA \
  -o "$OUT/exactcounts_wasm.mjs"

cp src/index.html src/style.css src/favicon.svg "$OUT/"
cp src/*.js "$OUT/"

echo "built $OUT/:"
ls -l "$OUT"
