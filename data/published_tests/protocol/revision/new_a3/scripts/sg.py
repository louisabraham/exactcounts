import re,sys
from xml.etree import ElementTree as ET
pat=re.compile(sys.argv[2],re.I)
t=ET.parse(sys.argv[1]).getroot()
def txt(e): return " ".join("".join(e.itertext()).split())
seen=set()
for tag in ["abstract","body","back"]:
  for sec in t.iter(tag):
    for p in sec.iter("p"):
        s=txt(p)
        for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])",s):
            if pat.search(sen) and sen not in seen: seen.add(sen); print("-",sen[:700])
