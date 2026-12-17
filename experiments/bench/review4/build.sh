#!/bin/sh
# Builds the drivers: NAME with the core headers, NAME_counted with the counted copy.
# usage: build.sh [NAME ...]   (default: tails merge ranks)
set -e
cd "$(dirname "$0")"
python3 make_counted.py
for f in ${*:-tails merge ranks}; do
  [ -f $f.cpp ] || continue
  c++ -O3 -std=c++17 -Wall -Wextra -Wno-unused-function -I ../../../core $f.cpp -o build/$f
  [ $f = ranks ] && continue  # the core counts its states and its multiply-adds
  c++ -O3 -std=c++17 -Wall -Wextra -Wno-unused-function -DCOUNTED -I build $f.cpp -o build/${f}_counted
done
