"""lit_infeasible/lit_infeasible.csv -> inputs/infeasible.csv
(papers that say an exact test was infeasible, or large GOF tests; targeted search).
r x c tables with r >= 3 get test_family contingency_rxc (out of scope for our tools; R fisher.test is run)."""
import csv, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PROTOCOL, BENFORD, row, meta, write

SRC = os.environ.get("SRC", os.path.join(PROTOCOL, "infeasible", "source.csv"))
rows, exc = [], []
for i, x in enumerate(csv.DictReader(open(SRC, newline=""))):
    c, t = x["counts"], x["test"]
    if "|" in c:
        parts = [list(map(int, p.split(":")[1].split(","))) for p in c.split("|")]
    elif ";" in c:
        parts = [list(map(int, p.split(","))) for p in c.split(";")]
    else:
        parts = list(map(int, c.split(",")))
    rp_txt = x["reported_p"]
    mc = "(MC)" in rp_txt
    rp = re.sub(r"\(.*?\)", "", rp_txt).replace("p", "").replace(" ", "").strip()
    if not re.match(r"^[<>]?\d*\.?\d+(e-?\d+)?$", rp): rp = ""
    used = x["used_instead"]
    method = "monte_carlo" if (mc or "Monte Carlo" in used or "permutation" in used) else "asymptotic"
    if isinstance(parts[0], list):
        fam = "contingency_2xk" if len(parts) == 2 else "contingency_rxc"
        null, stat = "", ("prob" if ("Fisher" in t or "exact" in t) else "chisq")
    else:
        fam = "gof_multinomial"; stat = "chisq"
        null = json.dumps(BENFORD if "Benford" in t else [1 / len(parts)] * len(parts))
    m = re.search(r"X2=([\d.]+)", used)
    notes = [f"reason given for not using an exact test: {x['reason_not_exact']}", f"used instead: {used}"]
    if not rp: notes.append(f"reported: {rp_txt}")
    if "d* test" in used or "Euclidean" in used: notes.append("the reported p is from a different test (d*)")
    r = row(id=f"infeasible-{i + 1:02d}", audit="infeasible", field=x["field"], doi=x["doi"].lower(), test_family=fam,
            test_reported=t, software_reported="not stated", method_reported=method, counts=json.dumps(parts),
            null_probs=null, exact_stat=stat, reported_statistic=f"X2={m.group(1)}" if m else "", reported_p=rp,
            data_source="table, exact", notes="; ".join(notes))
    n = meta(r)
    if n: r["notes"] += "; " + n
    rows.append(r)
write("infeasible", rows, exc)
