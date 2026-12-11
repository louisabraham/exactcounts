#!/bin/sh
# usage: show.sh <audit> <doi> [table filter]
cd /Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/old_field_1
p=$(grep ",$2," scripts/pmcids.csv | head -1 | cut -d, -f3)
echo "##### $1 $2 $p"
python3 -I scripts/oldrows.py ../../.. $1 $2
echo "--- paras"
python3 -I scripts/paras.py src/$p.xml | grep -v "^\[back" | cut -c1-500
echo "--- tables"
python3 -I scripts/tables.py src/$p.xml "$3" | cut -c1-400
