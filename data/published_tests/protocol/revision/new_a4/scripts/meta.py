import csv,sys,json
from xml.etree import ElementTree as ET
SRC='/Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/new_a4/src/'
out={}
for r in csv.DictReader(open('/Users/louis/code/fast-multinomial/data/published_tests/protocol/random_pmc/sample.csv')):
    k=int(r['rank'])
    if not 716<=k<=820: continue
    au=''; n=0
    try:
        t=ET.parse(SRC+r['pmcid']+'.xml').getroot()
        cs=[c for c in t.iter('contrib') if c.get('contrib-type')=='author']
        n=len(cs)
        names=[]
        for c in cs:
            s=c.find('.//surname')
            if s is not None: names.append(s.text); continue
            cn=c.find('.//collab')
            if cn is not None: names.append(' '.join(''.join(cn.itertext()).split()))
        au=names[0] if names else ''
        if len(names)==2: au=names[0]+' and '+names[1]
    except Exception as e: au='?'
    cit=au+(' et al. ' if n>2 else ' ')+r['year']
    out[k]=dict(pmcid=r['pmcid'],doi=r['doi'].lower(),journal=r['journal'],year=r['year'],citation=cit,n_auth=n)
json.dump(out,open(sys.argv[1],'w'),indent=0)
