import re,sys
from xml.etree import ElementTree as ET
pat=re.compile(sys.argv[2],re.I)
t=ET.parse(sys.argv[1]).getroot()
s=" ".join(" ".join(t.itertext()).split())
for m in pat.finditer(s): print("..."+s[max(0,m.start()-250):m.end()+250]+"...\n")
