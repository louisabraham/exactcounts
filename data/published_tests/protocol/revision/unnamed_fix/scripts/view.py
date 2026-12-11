import csv,re,sys,glob,json
from xml.etree import ElementTree as ET
B='/Users/louis/code/fast-multinomial/data/published_tests'
S=json.load(open(sys.argv[1]))
pat=re.compile(r"(\bchi|χ|Fisher|Mann|Wilcoxon|Kruskal|t-test|t test|Student|ANOVA|compared using|were compared|statistical(ly)? (analys|signific)|Kolmogorov|McNemar|test was|tests were|regression|P ?[<=]|p-value)",re.I)
rows=list(csv.DictReader(open(B+'/inputs/random_pmc.csv')))
def txt(e): return " ".join(" ".join(e.itertext()).split())
for r in sys.argv[2:]:
    v=S[r]; t=ET.parse(v['file']).getroot()
    print("#"*20,r,v['pmcid'],v['status'],'n_rec',v['n_rec'])
    for x in rows:
        if x['id'].startswith(f"random_pmc-{r}-"): print("  ROW",x['id'],'|',x['test_reported'][:90],'|',x['counts'][:50],'|',x['reported_p'],'|',x['data_source'][:30])
    body=t.find('.//body')
    seen=set()
    for p in (body.iter('p') if body is not None else []):
        s=txt(p)
        for sen in re.split(r"(?<=[.;])\s+(?=[A-Z])",s):
            if pat.search(sen) and sen not in seen: seen.add(sen); print("  -",sen[:400])
    for tw in t.iter('table-wrap'):
        lab=tw.find('label'); lab=txt(lab) if lab is not None else ''
        cap=tw.find('caption'); cap=txt(cap) if cap is not None else ''
        print("  === ",lab,cap[:250])
        for tr in tw.iter('tr'):
            print("   ", " | ".join(txt(c) for c in tr)[:220])
        for f in tw.iter('table-wrap-foot'): print("   FOOT:",txt(f)[:500])
