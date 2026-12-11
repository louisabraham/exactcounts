# for derived rows: the printed part (first column, or first row, or all but last column/row) must be tokens of the text
import csv,json,re,sys,os,unicodedata
from xml.etree import ElementTree as ET
B=sys.argv[1]
pm=dict(l.split()[:2] for l in open(os.path.join(B,"work/pmcids.txt")))
cache={}
def toks(r):
    if r not in cache:
        t=ET.parse(os.path.join(B,"src",pm[r]+".xml")).getroot()
        a=" ".join(unicodedata.normalize("NFKC"," ".join(t.itertext())).split())
        s=set(re.findall(r"\d+(?:[.,]\d+)?",a)); s|={x.replace(",","") for x in re.findall(r"\d{1,3}(?:,\d{3})+",a)}
        cache[r]=s
    return cache[r]
bad=0
for row in csv.DictReader(open(sys.argv[2])):
    if "derived" not in row["data_source"]: continue
    r=row["id"].split("-")[1]; c=json.loads(row["counts"]); T=toks(r)
    col0=[x[0] for x in c]; row0=c[0]
    allbutlastcol=[v for x in c for v in x[:-1]]; allbutlastrow=[v for x in c[:-1] for v in x]
    ok=any(all(str(v) in T for v in part) for part in (col0,row0,allbutlastcol,allbutlastrow))
    if not ok: bad+=1; print("FAIL",row["id"],c,row["data_source"])
print("derived rows failing:",bad)
