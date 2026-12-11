import sys; sys.path.insert(0,sys.argv[1])
from lib import *
exec(open(sys.argv[1]+"/data.py").read())
[r.update(citation="Çiyiltepe et al. 2022") for r in ROWS if r["citation"]=="Fulya et al. 2022"]
write(); print(len(ROWS),"rows",len(PAPERS),"papers")
