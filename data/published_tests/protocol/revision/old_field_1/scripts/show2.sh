#!/bin/sh
# compact viewer: show2.sh <audit> <doi>
cd /Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/old_field_1
p=$(grep ",$2," scripts/pmcids.csv | head -1 | cut -d, -f3)
echo "##### $1 $2 $p"
python3 -I scripts/oldrows.py ../../.. $1 $2 | cut -c1-230
echo "--- paras"
python3 -I scripts/paras.py src/$p.xml | grep -v "^\[back" | grep -v "^\[body/p\] Table" | grep -iE "χ|chi|fisher|freeman|mann|whitney|wilcoxon|kruskal|g.test|goodness|hardy|hwe|exact|monte|kolmogorov|power|segregat|p ?[<=>]" | cut -c1-330 | head -${3:-60}
echo "--- tables"
python3 -I scripts/tables.py src/$p.xml | cut -c1-260 | head -${4:-150}
