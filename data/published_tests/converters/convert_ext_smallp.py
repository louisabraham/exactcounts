"""lit_ext_smallp/literature_smallp.csv -> inputs/ext_smallp.csv (very small published p-values; targeted search)."""
import csv, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PROTOCOL, row, meta, write

SRC = os.environ.get("SRC", os.path.join(PROTOCOL, "ext_smallp", "source.csv"))
rows, exc = [], []
for i, x in enumerate(csv.DictReader(open(SRC, newline=""))):
    c = json.loads(x["counts"])
    if "x" in c:
        fam, counts = "gof_multinomial", c["x"]
        p = json.loads(x["null_probs"]); null = json.dumps([v / sum(p) for v in p])
    else:
        fam, counts, null = "contingency_2xk", [c["row1"], c["row2"]], ""
    m = x["method"].split()[0]
    method = m if m in ("asymptotic", "exact", "monte_carlo") else "unspecified"
    rp = re.sub(r"\(.*?\)", "", x["reported_p"]).replace(" ", "").strip()
    st = f"X2={x['reported_stat']}" if re.match(r"^\d*\.?\d+$", x["reported_stat"].strip()) else x["reported_stat"]
    # Fisher-labelled tests use the probability ordering, unless the audit found the value is the Pearson p
    stat = "prob" if (x["exact_test"].startswith("exact conditional, p") and "Fisher" in x["test"] and method == "exact") else "chisq"
    r = row(id=f"ext_smallp-{x['test_id']}", audit="ext_smallp", field=x["field"], doi=x["doi"].lower(), journal=x["journal"], year=x["year"],
            test_family=fam, test_reported=x["test"], software_reported=x["software"] or "not stated", method_reported=method,
            counts=json.dumps(counts), null_probs=null, exact_stat=stat, reported_statistic=st, reported_p=rp,
            data_source=x["source"], notes="; ".join(v for v in [("how the p is used: " + x["p_use"]) if x["p_use"] else "",
                                                                  ("threshold: " + x["threshold"]) if x["threshold"] else "", x["notes"]] if v))
    n = meta(r)
    if n: r["notes"] += "; " + n
    rows.append(r)
write("ext_smallp", rows, exc)
