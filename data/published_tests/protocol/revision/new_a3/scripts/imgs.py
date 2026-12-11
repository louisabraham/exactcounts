import sys
from xml.etree import ElementTree as ET
t=ET.parse(sys.argv[1]).getroot()
X='{http://www.w3.org/1999/xlink}href'
for tw in t.iter('table-wrap'):
    lab=tw.find('label'); lab="".join(lab.itertext()) if lab is not None else ''
    for g in tw.iter('graphic'): print(lab, g.get(X))
