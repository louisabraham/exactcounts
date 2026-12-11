import csv,json,sys,time,urllib.request,urllib.parse,os
H={'User-Agent':'research-client'}
def get(u,t=60):
    return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=t).read()
rows=list(csv.DictReader(open(sys.argv[1])))
out=sys.argv[2]; srcdir=sys.argv[3]
done={}
if os.path.exists(out):
    for r in csv.DictReader(open(out)): done[r['doi']]=r
res=[]
for r in rows:
    d=r['doi']
    if d in done and done[d]['status']=='ok': res.append(done[d]); continue
    pmcid=''; st=''
    try:
        q=urllib.parse.urlencode(dict(query=f'DOI:"{d}"',format='json',resultType='lite'))
        j=json.loads(get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+q))
        for x in j['resultList']['result']:
            if x.get('pmcid'): pmcid=x['pmcid']; break
    except Exception as e: st='search_fail '+str(e)[:50]
    time.sleep(0.4)
    if not pmcid:
        try:
            q=urllib.parse.urlencode(dict(ids=d,format='json',tool='research-client'))
            j=json.loads(get('https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?'+q))
            pmcid=j['records'][0].get('pmcid','')
        except Exception as e: pass
    if pmcid:
        fn=f'{srcdir}/{pmcid}.xml'
        if not os.path.exists(fn):
            data=None
            try: data=get(f'https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord&identifier=oai:pubmedcentral.nih.gov:{pmcid[3:]}&metadataPrefix=pmc',60)
            except Exception as e: st='oai_fail '
            if not data or b'<body' not in data:
                try: data=get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML',90); st+='epmc'
                except Exception as e: st+='epmc_fail '
            if False:
                try:
                    data2=get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id='+pmcid[3:],90)
                    if b'<body' in data2 or not data: data=data2; st+='ncbi'
                except Exception as e: st+='ncbi_fail'
            if data: open(fn,'wb').write(data)
        body=b'<body' in open(fn,'rb').read() if os.path.exists(fn) else False
        st=('ok' if body else 'no_body '+st)
    else: st=st or 'no_pmcid'
    print(r['audit'],d,pmcid,st,flush=True)
    res.append(dict(audit=r['audit'],doi=d,pmcid=pmcid,status=st))
    time.sleep(0.4)
w=csv.DictWriter(open(out,'w',newline=''),fieldnames=['audit','doi','pmcid','status']); w.writeheader(); w.writerows(res)
