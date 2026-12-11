import csv,sys,time,urllib.request,os
out=sys.argv[1]
rows=[r for r in csv.DictReader(open(sys.argv[2])) if 401<=int(r['rank'])<=505]
for r in rows:
    p=r['pmcid']; f=os.path.join(out,p+'.xml')
    if os.path.exists(f) and os.path.getsize(f)>2000: continue
    ok=False
    for url in ["https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="+p[3:],
                "https://www.ebi.ac.uk/europepmc/webservices/rest/%s/fullTextXML"%p]:
        for k in range(2):
            try:
                req=urllib.request.Request(url,headers={'User-Agent':'research-client'})
                d=urllib.request.urlopen(req,timeout=60).read()
                if len(d)>2000:
                    open(f,'wb').write(d); ok=True; break
            except Exception as e: print(p,url[:30],e); time.sleep(2)
        if ok: break
    print(r['rank'],p,ok,flush=True); time.sleep(0.4)
