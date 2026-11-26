"""lit_ext_large/lit_ext_large.csv -> inputs/ext_large.csv (large tables and scans; targeted search)."""
import csv, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PROTOCOL, row, meta, parse_reported, write

SRC = os.environ.get("SRC", os.path.join(PROTOCOL, "ext_large", "source.csv"))
rows, exc = [], []
for i, x in enumerate(csv.DictReader(open(SRC, newline=""))):
    if not x["counts"].strip().startswith("["):
        exc.append(dict(audit="ext_large", doi=x["doi"], test_reported=x["test_reported"], reason="counts not published: " + x["counts"]))
        continue
    counts = json.loads(x["counts"])
    gof = bool(x["null_probs"].strip())
    st, rp, sig, alpha = parse_reported(x["reported_statistic_p"])
    if not rp and "exact test" in x["reported_statistic_p"]:
        rp = x["reported_statistic_p"].split("p")[-1].strip("=< ")
    err = x["reporting_error"]
    method = x["method"] if x["method"] in ("asymptotic", "exact", "monte_carlo") else "monte_carlo"
    rec = x["reconstruction_notes"]
    rebuilt = "rebuilt" in rec
    r = row(id=f"ext_large-{i + 1:02d}", audit="ext_large", field=x["field"], doi=x["doi"].lower(), journal=x["journal"], year=x["year"],
            test_family="gof_multinomial" if gof else "contingency_2xk", test_reported=x["test_reported"],
            software_reported=x["software"], method_reported=method, counts=json.dumps(counts),
            null_probs=x["null_probs"] if gof else "",
            exact_stat="prob" if x["exact_statistic"].startswith("table probability") else "chisq",
            alpha=alpha, reported_statistic=st, reported_p=rp, reported_significant=sig,
            data_source=("rebuilt: " if rebuilt else "") + x["source"], reconstruction_note=rec if rec != "counts as published" else "",
            reporting_error_manual="true" if err.startswith("yes") else "",
            reporting_error_note=err[4:].strip() if err.startswith("yes") else "",
            notes=("audit: " + err) if err and not err.startswith(("yes", "no", "unknown")) else (err if err.startswith("no:") else ""))
    if not rp and not sig and "conventional" not in x["reported_statistic_p"]:
        r["notes"] = (r["notes"] + "; " if r["notes"] else "") + "reported: " + x["reported_statistic_p"]
    n = meta(r)
    if n: r["notes"] = (r["notes"] + "; " if r["notes"] else "") + n
    rows.append(r)
write("ext_large", rows, exc)
