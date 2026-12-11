import csv,sys,time,urllib.request,os
src=sys.argv[1]; lo,hi=int(sys.argv[2]),int(sys.argv[3])
rows=[r for r in csv.DictReader(open(sys.argv[4])) if lo<=int(r['rank'])<=hi]
H={'User-Agent':'research-client'}
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=60).read()
for r in rows:
    p=r['pmcid']; f=os.path.join(src,f"{int(r['rank']):03d}_{p}.xml")
    if os.path.exists(f) and os.path.getsize(f)>2000: continue
    ok=False
    for u in [f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={p[3:]}&retmode=xml",
              f"https://www.ebi.ac.uk/europepmc/webservices/rest/{p}/fullTextXML"]:
        try:
            d=get(u)
            if len(d)>2000 and b'<body' in d:
                open(f,'wb').write(d); ok=True; break
            else: print(p,'short/no body',len(d),u[:30])
        except Exception as e: print(p,'ERR',e,u[:30])
        time.sleep(0.5)
    print(r['rank'],p,'ok' if ok else 'FAIL',flush=True)
    time.sleep(1.2)
