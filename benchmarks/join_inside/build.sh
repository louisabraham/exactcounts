#!/bin/sh
# builds ./driver: the core headers of the repository, with code/rxc.hpp (the experimental copy of
# core/exactcounts/rxc.hpp that can join inside the middle column) in place of the core rxc.hpp
set -e
cd "$(dirname "$0")"
rm -rf build && mkdir -p build/exactcounts
cp ../../core/exactcounts/*.hpp build/exactcounts/
cp code/rxc.hpp build/exactcounts/rxc.hpp
c++ -O3 -std=c++17 -I build code/driver.cpp -o driver
echo "built ./driver"
