import sys,urllib.request,time,os
lst,out=sys.argv[1],sys.argv[2]
for line in open(lst):
    rank,pmc=line.split()
    f=os.path.join(out,pmc+'.xml')
    if os.path.exists(f) and os.path.getsize(f)>2000: continue
    ok=False
    for url in ["https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="+pmc[3:],
                "https://www.ebi.ac.uk/europepmc/webservices/rest/"+pmc+"/fullTextXML"]:
        for a in range(2):
            try:
                r=urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'research-client'}),timeout=60).read()
                if len(r)>2000 and b'<body' in r:
                    open(f,'wb').write(r); ok=True; break
            except Exception as e: print(pmc,url[:30],e,file=sys.stderr)
            time.sleep(3)
        if ok: break
    print(rank,pmc,ok,os.path.getsize(f) if ok else 0,flush=True)
    time.sleep(1.5)
