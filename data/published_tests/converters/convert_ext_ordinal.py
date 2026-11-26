"""lit_ext_ordinal/lit_ext_ordinal.csv -> inputs/ext_ordinal.csv
(ordinal per-level counts and 2 x 2 Barnard/Boschloo tests; targeted search)."""
import csv, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PROTOCOL, row, meta, parse_reported, write

SRC = os.environ.get("SRC", os.path.join(PROTOCOL, "ext_ordinal", "source.csv"))
rows, exc = [], []
for x in csv.DictReader(open(SRC, newline="")):
    c = json.loads(x["counts_json"])
    tr = x["test_reported"]; meth = x["method"]
    rp = re.sub(r"\(.*?\)", "", x["reported_p"]).strip().replace(" ", "")
    st, _, _, _ = parse_reported(x["reported_stat"])
    notes = [x["note"]] if x["note"] else []
    tp, alt, stat = "", "two-sided", ""
    if x["family"].startswith("2 x 2"):
        test = "barnard" if "barnard" in x["family"] else "boschloo"
        alt = "greater" if "greater" in meth or "1-sided" in tr else "two-sided"
        fam, tp = "unconditional_2x2", json.dumps({"test": test, "alternative": alt})
        counts = [c["x"], c["y"]]
        method = "exact"
        if tr == "Fisher exact":
            notes.append("the paper used Fisher's exact test (its p is in extra.exact_p_fisher); the Boschloo test is computed as the unconditional alternative")
    else:
        counts = [c["x"], c["y"]]
        if ("chi-square" in tr or "Pearson" in tr) and "Mann" not in tr and "MWU also" not in tr or tr.startswith("chi-square or Fisher") \
                or tr.startswith("Fisher or Pearson"):
            fam, stat = "contingency_2xk", "chisq"
            notes.append("ordinal outcome tested as a nominal table (order ignored)")
        elif "MWU also run" in tr:
            fam, stat = "contingency_2xk", "chisq"
            notes.append("reported p is the Pearson chi-square (order ignored); the paper also ran Mann-Whitney")
        else:
            fam, stat = "rank_ties", "mwu"
        method = "asymptotic" if ("asymptotic" in meth or "SPSS" in meth or "R 4" in meth) else "unspecified"
        if "Fisher exact or Mann" in tr:
            method = "unspecified"
    r = row(id=f"ext_ordinal-{x['case_id']}", audit="ext_ordinal", field=x["field"], doi=x["doi"].lower(), journal=x["journal"], year=x["year"],
            test_family=fam, test_reported=f"{tr} ({x['comparison']})" if x["comparison"] else tr, software_reported=meth,
            method_reported=method, counts=json.dumps(counts), test_params=tp, exact_stat=stat, alternative=alt,
            reported_statistic=st, reported_p=rp, data_source=x["source"], notes="; ".join(notes))
    n = meta(r)
    if n: r["notes"] += ("; " if r["notes"] else "") + n
    rows.append(r)
write("ext_ordinal", rows, exc)
