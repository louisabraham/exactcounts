import sys,time,urllib.request,os
out=sys.argv[1]
for line in open(sys.argv[2]):
    r,p=line.split()
    fn=os.path.join(out,f"{r}_{p}.xml")
    if os.path.exists(fn) and os.path.getsize(fn)>2000: continue
    for att in range(3):
        try:
            u=f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={p[3:]}&rettype=xml"
            d=urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"research-client"}),timeout=60).read()
            open(fn,"wb").write(d); print(r,p,len(d),flush=True); break
        except Exception as e:
            print(r,p,"ERR",e,flush=True); time.sleep(3)
    time.sleep(0.5)
