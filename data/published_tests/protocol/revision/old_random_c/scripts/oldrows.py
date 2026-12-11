# usage: python3 oldrows.py RANK -> compact old rows of that rank
import csv,re,sys
r=list(csv.DictReader(open(sys.argv[2] if len(sys.argv)>2 else "../../../inputs/random_pmc.csv")))
for x in r:
    m=re.match(r"random_pmc-(\d+)-",x["id"])
    if m and m.group(1)==sys.argv[1]:
        print(x["id"],"|",x["test_family"],"|",x["test_reported"],"|",x["method_reported"],"|",x["counts"] or ("k=%s r=%s n=%s"%(x["k_paper"],x["r_paper"],x["n_paper"])),"| p=",x["reported_p"],"|",x["data_source"],"|",x["notes"])
