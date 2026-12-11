import csv,sys,json
rank=sys.argv[1]; n=len(json.load(open(f"json/r{rank}.json")))
rows=list(csv.DictReader(open("new_rows.csv",newline="")))
h=next(csv.reader(open("new_rows.csv")))
keep=[r for r in rows if not (r["id"].startswith(f"random_pmc-{rank}-") and int(r["id"].split("-")[-1])>n)]
w=csv.DictWriter(open("new_rows.csv","w",newline=""),fieldnames=h); w.writeheader(); w.writerows(keep)
print(len(rows),"->",len(keep))
