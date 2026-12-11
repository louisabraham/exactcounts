import sys,glob,re,json
from xml.etree import ElementTree as ET
out={}
for f in sorted(glob.glob(sys.argv[1]+"/*.xml")):
    rank=int(f.split("/")[-1][:3])
    t=ET.parse(f).getroot()
    sn=t.find(".//contrib-group/contrib/name/surname")
    if sn is None: sn=t.find(".//contrib/name/surname")
    col=t.find(".//contrib-group/contrib/collab")
    nm="".join(sn.itertext()) if sn is not None else ("".join(col.itertext()) if col is not None else "")
    n=len([c for c in t.findall('.//article-meta/contrib-group/contrib') if c.get('contrib-type','author')=='author'])
    art=t.find(".//article"); art=art if art is not None else t
    out[rank]=dict(surname=nm.strip(),nauth=n,type=art.get('article-type'))
json.dump(out,open(sys.argv[2],"w"),indent=0,ensure_ascii=False)
