import sys
from xml.etree import ElementTree as ET
for f in sys.argv[1:]:
    t=ET.parse(f).getroot()
    s=t.find(".//contrib[@contrib-type='author']/name/surname")
    y=t.find(".//pub-date/year")
    print(f.split('/')[-1], s.text if s is not None else '?', y.text if y is not None else '?')
