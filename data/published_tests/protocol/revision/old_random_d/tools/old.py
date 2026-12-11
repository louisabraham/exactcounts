import csv,sys
for x in csv.DictReader(open(sys.argv[1])):
    r=x["id"].split("-")[1]
    if r==sys.argv[2]:
        print(x["id"],"|",x["test_family"],"|",x["test_reported"],"|",x["method_reported"],"|",x["exact_stat"],"|",x["counts"] or (x["k_paper"],x["r_paper"],x["n_paper"]),"|p",x["reported_p"],x["reported_statistic"],"|",x["data_source"],"|",x["notes"][:200])
