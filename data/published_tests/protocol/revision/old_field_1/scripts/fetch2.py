import csv,json,time,urllib.request,os
H={'User-Agent':'research-client'}
def get(u,t=60): return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=t).read()
m=json.load(open('scripts/idconv.json'))
res=[]
for r in csv.DictReader(open('scripts/papers_in.csv')):
    p=m[r['doi'].lower()]; fn=f'src/{p}.xml'; st=''
    if not os.path.exists(fn) or b'<body' not in open(fn,'rb').read():
        for u in [f'https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord&identifier=oai:pubmedcentral.nih.gov:{p[3:]}&metadataPrefix=pmc', f'https://www.ebi.ac.uk/europepmc/webservices/rest/{p}/fullTextXML']:
            try:
                data=get(u)
                if b'<body' in data: open(fn,'wb').write(data); break
                st+='nobody;'
            except Exception as e: st+=str(e)[:40]+';'
            time.sleep(0.5)
        time.sleep(0.4)
    ok=os.path.exists(fn) and b'<body' in open(fn,'rb').read()
    res.append(dict(audit=r['audit'],doi=r['doi'],pmcid=p,status='ok' if ok else 'no_body '+st))
    print(res[-1],flush=True)
w=csv.DictWriter(open('scripts/pmcids.csv','w',newline=''),fieldnames=['audit','doi','pmcid','status']); w.writeheader(); w.writerows(res)
