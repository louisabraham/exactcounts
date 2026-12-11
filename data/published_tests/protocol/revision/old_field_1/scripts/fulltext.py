# normalised full text of an xml (used by checks)
import sys,re
from xml.etree import ElementTree as ET
def _load(fn):
    t=ET.parse(fn).getroot()
    for e in t.iter():
        if isinstance(e.tag,str) and '}' in e.tag: e.tag=e.tag.split('}',1)[1]
    a=t.find('.//article')
    return a if a is not None else t
def fulltext(fn):
    t=_load(fn)
    return " ".join(" ".join(t.itertext()).split())
if __name__=='__main__': print(fulltext(sys.argv[1]))
