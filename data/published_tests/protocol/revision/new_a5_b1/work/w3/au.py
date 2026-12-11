import sys
from xml.etree import ElementTree as ET
t=ET.parse(sys.argv[1]).getroot()
cs=[c for c in t.iter('contrib') if c.get('contrib-type') in ('author',None)]
for c in cs:
    s=c.find('.//surname')
    if s is None: s=c.find('.//collab')
    if s is not None:
        print("".join(s.itertext())); break
