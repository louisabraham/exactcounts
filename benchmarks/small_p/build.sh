#!/bin/sh
# Builds the exact enumerator (needs GMP; on macOS: brew install gmp).
set -e
cd "$(dirname "$0")"
mkdir -p build
P=$(brew --prefix gmp 2>/dev/null || echo /usr/local)
for f in enum_exact rows_k3; do
  c++ -O2 -std=c++17 -Wall -Wextra -I"$P/include" $f.cpp -L"$P/lib" -lgmp -o build/$f.new
  mv build/$f.new build/$f
done
