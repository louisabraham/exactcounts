"""protocol/other_algorithms/source.csv -> inputs/other_algorithms.csv
(discrete KS, max-|z| digit tests (boxes); targeted search). Exact p by recompute.py (exactcounts)."""
import csv, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import BENFORD, row, meta, write

SRC = os.environ.get("SRC", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "protocol", "other_algorithms", "source.csv"))
NOT_SIG = ("not significant", "conforms", "n.s.")
rows, exc = [], []
for i, x in enumerate(csv.DictReader(open(SRC, newline=""))):
    t, c, rs, rpt = x["test_reported"], x["counts"].strip(), x["reported_stat"], x["reported_p"]
    base = dict(id=f"other_algorithms-{i + 1:02d}", audit="other_algorithms", field=x["field"], doi=x["doi"].lower(),
                journal=x["journal"], year=x["year"], test_reported=t, software_reported=x["software"] or "not stated",
                method_reported="asymptotic", data_source="table, exact")
    notes = [f"paper's method: {x['method_used']}"] + ([x["note"]] if x["note"] else [])
    sig = ""
    low = rpt.lower()
    if low.startswith(NOT_SIG) or low == "conforms": sig = "false"
    elif low.startswith(("reject", "non-conformity")) or "significant at 5%" in low: sig = "true"
    rp = rpt if re.match(r"^[<>]?\d*\.?\d+$", rpt.strip()) else ""
    m = re.search(r"\bD\s*=\s*(\d*\.?\d+)", rs)
    st = f"D={m.group(1)}" if m else ""
    rebuilt = "round(" in x["note"] or "shares x" in x["note"] or "% x N" in x["note"]
    if rebuilt:
        base["data_source"] = "rebuilt"; base["reconstruction_note"] = x["note"]
    if c.startswith("{"):                                   # two-sample KS
        d = json.loads(c); counts = list(d.values())
        r = row(**base, test_family="ks_discrete", counts=json.dumps(counts), exact_stat="ks2",
                reported_statistic=st, reported_p=rp, reported_significant=sig)
    elif c.startswith("[") and ("KS" in t or "Kolmogorov" in t):
        counts = json.loads(c)
        approx = "ks2_on_proportions" if "proportions" in x["method_used"] else "kolmogorov_asymptotic"
        r = row(**base, test_family="ks_discrete", counts=json.dumps(counts), null_probs=json.dumps(BENFORD), exact_stat="ks1",
                test_params=json.dumps({"approx": approx}), reported_statistic=st, reported_p=rp, reported_significant=sig)
    elif c.startswith("[") and ("Nigrini" in t or "residual" in t):
        counts = json.loads(c)
        kind = "pearson_residual" if "residual" in t else "nigrini_cc"
        mz = re.search(r"(?:z|\|r\|)\s*=\s*(\d*\.?\d+)", rs)
        r = row(**base, test_family="maxz_box", counts=json.dumps(counts), null_probs=json.dumps(BENFORD), exact_stat="maxz",
                test_params=json.dumps({"z": kind}), reported_statistic=f"Z={mz.group(1)}" if mz else "", reported_p=rp,
                reported_significant=sig)
        if "per-digit" in low or "digit 2 significant" in low:
            notes.append("the paper flags single digits without a multiplicity correction; the dataset tests the largest z (family-wise)")
        if kind == "pearson_residual":
            notes.append("paper's rule: >= 2 cells with |r| >= 1.96 = non-conformity; the dataset tests the largest |r|")
    elif m and re.match(r"^\d+$", x["n"].strip()) and ("KS" in t or "Kolmogorov" in t):   # only D and n published
        r = row(**base, test_family="ks_discrete", counts="", null_probs=json.dumps(BENFORD), exact_stat="ks1",
                test_params=json.dumps({"D": float(m.group(1)), "n": int(x["n"]), "approx": "kolmogorov_asymptotic"}),
                reported_statistic=st, reported_p=rp, reported_significant=sig)
        r["data_source"] = "text (D and n only; the exact p needs only D, n and the null)"
        notes.append("D is rounded in the paper: the exact p is for the printed D")
    else:
        exc.append(dict(audit="other_algorithms", doi=x["doi"], test_reported=t, reason=f"no counts or statistic to recompute: {c[:80]}"))
        continue
    r["notes"] = "; ".join(notes)
    n = meta(r)
    if n: r["notes"] += "; " + n
    rows.append(r)
write("other_algorithms", rows, exc)
