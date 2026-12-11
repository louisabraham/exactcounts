import sys,re
from xml.etree import ElementTree as ET
t=ET.parse(sys.argv[1]).getroot(); pat=re.compile(sys.argv[2])
def walk(e,path):
    for c in e:
        if c.tag=='sec':
            ti=c.find('title'); walk(c,path+[" ".join("".join(ti.itertext()).split()) if ti is not None else '?'])
        elif c.tag=='p':
            s=" ".join("".join(c.itertext()).split())
            if pat.search(s): print(' > '.join(path),'::',s[:1500],'\n')
        else: walk(c,path)
walk(t.find('.//body'),[])
