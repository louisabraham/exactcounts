#!/bin/bash
# quick view for quotes: old rows, test sentences, table captions/footnotes
cd "$(dirname "$0")/.."
for r in "$@"; do
echo "################ RANK $r"
python3 tools/old.py ../../../inputs/random_pmc.csv $r
grep -iE "chi|χ|Χ|fisher|exact|mann|whitney|wilcoxon|kruskal|kolmogorov|goodness|mcnemar|yates|likelihood ratio|g-test|spss|stata|graphpad|R version|software|statistical(ly)? (analys|method)|compared using|were compared|was used to compare" work/dump/$r.txt | grep -v "^===" | cut -c1-700
grep -E "^=== |FOOT" work/dump/$r.txt | cut -c1-500
done
