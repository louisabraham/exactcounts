import sys,time,urllib.request,os
out=sys.argv[2]
for line in open(sys.argv[1]):
    rank,pmc=line.split()
    f=os.path.join(out,f"{rank}_{pmc}.xml")
    if os.path.exists(f) and os.path.getsize(f)>5000: continue
    ok=False
    for url in [f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML", f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmc[3:]}&retmode=xml",
                f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML"]:
        for t in range(3):
            try:
                req=urllib.request.Request(url,headers={"User-Agent":"research-client"})
                d=urllib.request.urlopen(req,timeout=60).read()
                if len(d)>5000 and b"<body" in d:
                    open(f,"wb").write(d); ok=True; break
            except Exception as e:
                print(rank,url[:40],e,file=sys.stderr)
            time.sleep(1.5)
        if ok: break
    print(rank,pmc,"ok" if ok else "FAIL",flush=True)
    time.sleep(0.5)
