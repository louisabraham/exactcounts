import re,sys
from xml.etree import ElementTree as ET
pat=re.compile(r"(Kolmogorov|Smirnov|Anderson.Darling|Cram[eé]r|Kuiper|\bKS\b|K-S|ks\.test|kstest|ks_2samp|\bSPSS\b|\bStata\b|\bR \(|R version|scipy|software)",re.I)
for f in sys.argv[1:]:
    try: t=ET.parse(f).getroot()
    except Exception as e: print("#####",f,"PARSE FAIL"); continue
    a=t.find(".//article-title"); title="".join(a.itertext())[:90] if a is not None else ""
    print("#####",f,title)
    for p in list(t.iter("p"))+list(t.iter("caption")):
        s=" ".join("".join(p.itertext()).split())
        for sen in re.split(r"(?<=[.;])\s+",s):
            if pat.search(sen): print("  -",sen[:350])
