#!/bin/sh
# Builds the drivers: NAME with the core headers, NAME_counted with the counted copy.
set -e
cd "$(dirname "$0")"
python3 make_counted.py
for f in tails merge ranks; do
  [ -f $f.cpp ] || continue
  c++ -O3 -std=c++17 -Wall -Wextra -Wno-unused-function -I ../../../core $f.cpp -o build/$f
  c++ -O3 -std=c++17 -Wall -Wextra -Wno-unused-function -DCOUNTED -I build $f.cpp -o build/${f}_counted
done
