#!/bin/bash
cd "$(dirname "$0")/../src"
while read r id st; do
  n=${id#PMC}
  f="$id.xml"
  [ -s "$f" ] && grep -q "<body" "$f" && continue
  curl -s -A "research-client" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=$n&retmode=xml" -o "$f"
  sleep 1.5
done < ../work/pmcids.txt
