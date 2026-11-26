import sys, json, urllib.request, urllib.parse, time
term=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 60
u="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"+urllib.parse.urlencode(dict(db="pmc",term=term,retmax=n,retmode="json",sort="relevance"))
d=json.load(urllib.request.urlopen(u)); ids=d["esearchresult"]["idlist"]; print("hits",d["esearchresult"]["count"])
if not ids: sys.exit()
time.sleep(0.4)
u="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"+urllib.parse.urlencode(dict(db="pmc",id=",".join(ids),retmode="json"))
s=json.load(urllib.request.urlopen(u))["result"]
for i in ids:
    r=s[i]; doi=[a["value"] for a in r.get("articleids",[]) if a["idtype"]=="doi"]
    print("PMC"+i, doi[0] if doi else "", r.get("source"), r.get("pubdate","")[:4], r.get("title","")[:100])
