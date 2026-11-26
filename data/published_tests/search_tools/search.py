import json,sys,urllib.request,urllib.parse
q=sys.argv[1]+' AND PUB_YEAR:[2018 TO 2026] AND OPEN_ACCESS:y AND HAS_FT:y'
u="https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode(dict(query=q,format='json',pageSize=sys.argv[2] if len(sys.argv)>2 else 30,resultType='lite'))
import time
for i in range(1):
    try: d=json.load(urllib.request.urlopen(u,timeout=50)); break
    except Exception as e: time.sleep(2)
print(d['hitCount'])
for r in d['resultList']['result']: print(r.get('pmcid'),r.get('doi'),'|',r.get('journalTitle'),r.get('pubYear'),'|',r['title'][:90])
