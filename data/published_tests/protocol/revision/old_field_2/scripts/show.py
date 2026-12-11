"""Show the old rows of a paper and its text.  Usage: python3 -I show.py <audit> <n|doi> [rows|paras|tables|all] [maxchars]"""
import csv, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "..", "..", "..", "..")
audit, key = sys.argv[1], sys.argv[2]
mode = sys.argv[3] if len(sys.argv) > 3 else "all"
mx = int(sys.argv[4]) if len(sys.argv) > 4 else 60000
rows = list(csv.DictReader(open(os.path.join(D, "inputs", audit + ".csv"), encoding="utf-8")))
dois = []
for r in rows:
    if r["doi"] not in dois:
        dois.append(r["doi"])
doi = dois[int(key) - 1] if key.isdigit() else key
print("PAPER", dois.index(doi) + 1, "of", len(dois), doi)
if True:
    for r in rows:
        if r["doi"] == doi:
            print("ROW", r["id"], "|", r["test_family"], "|", r["test_reported"], "|", r["software_reported"], "|", r["method_reported"],
                  "|", r["counts"] or ("k%s r%s n%s x%s" % (r["k_paper"], r["r_paper"], r["n_paper"], r["n_tests_same_size"])),
                  "| stat", r["reported_statistic"], "| p", r["reported_p"], "| src", r["data_source"][:60], "| notes", r["notes"][:300])
base = os.path.join(HERE, "..", "src", audit, doi.replace("/", "_").replace(":", "_"))
f = base + ".xml" if os.path.exists(base + ".xml") else base + ".txt"
print("FILE", f)
if mode != "rows":
    m = mode if mode in ("paras", "tables", "sent") else "all"
    out = subprocess.run([sys.executable, "-I", os.path.join(HERE, "paras.py"), f, m], capture_output=True, text=True).stdout
    print(out[:mx])
