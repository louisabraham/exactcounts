"""Helpers to write the rows of part new_b2. The paper blocks are in rows.py."""
import csv, json, os, glob, re
from xml.etree import ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
PART = os.path.dirname(HERE)
ROOT = os.path.abspath(os.path.join(PART, "..", "..", ".."))
SAMPLE = {r["rank"]: r for r in csv.DictReader(open(os.path.join(ROOT, "protocol/random_pmc/sample_b.csv")))}
HEADER = open(os.path.join(ROOT, "inputs/random_pmc.csv")).readline().strip().split(",") + ["method_quote", "method_quote_location"]
PHEADER = open(os.path.join(ROOT, "protocol/random_pmc/papers.csv")).readline().strip().split(",") + ["stratum"]

ROWS = []
PAPERS = []
_cur = {}
_ctx = {}


def _first_author(rank):
    fs = glob.glob(os.path.join(PART, "src", f"{rank}_*.xml"))
    if not fs:
        return "Unknown"
    try:
        t = ET.parse(fs[0]).getroot()
    except Exception:
        return "Unknown"
    for c in t.iter("contrib"):
        if c.get("contrib-type", "author") != "author":
            continue
        s = c.find(".//surname")
        if s is not None:
            return "".join(s.itertext()).strip()
        cn = c.find(".//collab")
        if cn is not None:
            return " ".join("".join(cn.itertext()).split())
    return "Unknown"


def paper(rank, field, status, n_tests=None, n_with=None, note="", citation=None):
    """Start a paper. n_tests / n_with default to the number of rows written."""
    global _cur, _ctx
    s = SAMPLE[str(rank)]
    if citation is None:
        a = _first_author(rank)
        citation = f"{a} et al. {s['year']}"
    _cur = dict(rank=rank, field=field, status=status, n_tests=n_tests, n_with=n_with, note=note,
                doi=s["doi"].lower(), journal=s["journal"], year=s["year"], pmcid=s["pmcid"], citation=citation, j=0)
    PAPERS.append(_cur)
    _ctx = dict(rule=None, software="not stated", quote="none", loc="", test="", method="unspecified", stat="chisq",
                groups=("group 1", "group 2"), n=None, alt="two-sided", alpha="0.05", src="table 1")


def ctx(**kw):
    _ctx.update(kw)


def _row(test_reported, counts, p, family=None, method=None, stat=None, ds=None, notes="", quote=None, loc=None,
         sig="", statistic="", software=None, recon="", err="", errnote="", null=None, alt=None, alpha=None,
         counts_public=True, k_paper="", r_paper="", n_paper="", n_same="", why="", avail="", in_paper="true",
         test_params=""):
    _cur["j"] += 1
    if counts is not None and counts_public:
        c = counts
        if isinstance(c[0], list) and len(c) > 2 and all(len(x) == 2 for x in c):
            c = [list(x) for x in zip(*c)]
        counts = c
        if family is None:
            if not isinstance(c[0], list):
                family = "gof_multinomial"
            elif len(c) == 2:
                family = "contingency_2xk"
            else:
                family = "contingency_rxc"
    r = {h: "" for h in HEADER}
    r.update({
        "id": f"random_pmc-b{_cur['rank']}-{_cur['j']}", "audit": "random_pmc", "field": _cur["field"],
        "doi": _cur["doi"], "citation": _cur["citation"], "journal": _cur["journal"], "year": _cur["year"],
        "test_family": family, "test_reported": test_reported,
        "software_reported": software or _ctx["software"],
        "method_reported": method or _ctx["method"], "in_paper": in_paper,
        "counts": json.dumps(counts) if (counts is not None and counts_public) else "",
        "null_probs": json.dumps(null) if null else "",
        "test_params": test_params,
        "exact_stat": (stat if stat is not None else (_ctx["rule"](counts) if _ctx.get("rule") else _ctx["stat"])) if counts_public else "",
        "alternative": (alt or _ctx["alt"]) if counts_public else "",
        "alpha": (alpha or _ctx["alpha"]) if counts_public else "",
        "reported_statistic": statistic, "reported_p": p if counts_public else "",
        "reported_significant": sig, "data_source": ds or "", "reconstruction_note": recon,
        "reporting_error_manual": err, "reporting_error_note": errnote, "notes": notes,
        "counts_public": "true" if counts_public else "false",
        "k_paper": k_paper, "r_paper": r_paper, "n_paper": n_paper, "n_tests_same_size": n_same,
        "why_not_exact": why, "data_availability": avail,
        "method_quote": quote if quote is not None else _ctx["quote"],
        "method_quote_location": loc if loc is not None else _ctx["loc"],
    })
    if r["method_quote"] == "none":
        r["method_quote_location"] = ""
    ROWS.append(r)
    return r


def _tr(label, k):
    t = _ctx["test"]
    return f"{t}, {label}" + (f" ({k})" if k else "")


def yn(label, a, b, p, n=None, src=None, notes=None, **kw):
    """Binary variable: a of n1 in group 1, b of n2 in group 2 (no = n - yes)."""
    n1, n2 = n or _ctx["n"]
    g1, g2 = _ctx["groups"]
    counts = [[a, n1 - a], [b, n2 - b]]
    ds = f"{src or _ctx['src']}, derived: n minus yes"
    nt = f"rows: {g1} (n={n1}) / {g2} (n={n2}); columns: yes / no (derived)"
    if notes:
        nt += "; " + notes
    return _row(_tr(label, "2x2"), counts, p, ds=ds, notes=nt, **kw)


def tab(label, counts, p, src=None, notes=None, orient=None, exact=True, **kw):
    """Table as printed. counts = [[group 1 per level], [group 2 per level]] (or levels x groups; transposed)."""
    c = counts
    if isinstance(c[0], list) and len(c) > 2 and all(len(x) == 2 for x in c):
        c = [list(x) for x in zip(*c)]
    k = f"{len(c)}x{len(c[0])}" if isinstance(c[0], list) else ""
    if isinstance(c[0], list) and len(c) == 2:
        g1, g2 = _ctx["groups"][:2]
    ds = kw.pop("ds", None) or f"{src or _ctx['src']}, " + ("exact" if exact else "derived")
    if orient is None and isinstance(c[0], list):
        gs = _ctx["groups"]
        if len(c) == len(gs):
            orient = "rows: " + " / ".join(gs) + "; columns: levels as printed"
        else:
            orient = "columns: " + " / ".join(gs) + "; rows: levels as printed"
    nt = orient or ""
    if notes:
        nt += ("; " if nt else "") + notes
    return _row(_tr(label, k), c, p, ds=ds, notes=nt, **kw)


def sizes(test_reported, k, r, n, family="contingency_2xk", n_same="1", avail="not stated", **kw):
    return _row(test_reported, None, "", family=family, counts_public=False, k_paper=str(k), r_paper=str(r),
                n_paper=str(n), n_same=str(n_same), avail=avail, stat="", **kw)


def raw(test_reported, counts, p, **kw):
    return _row(test_reported, counts, p, **kw)


def write():
    out = os.path.join(PART, "new_rows.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, HEADER)
        w.writeheader()
        for r in ROWS:
            w.writerow(r)
    with open(os.path.join(PART, "papers.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, PHEADER)
        w.writeheader()
        for p in PAPERS:
            nrec = sum(1 for r in ROWS if r["id"].startswith(f"random_pmc-b{p['rank']}-"))
            nrec_c = sum(1 for r in ROWS if r["id"].startswith(f"random_pmc-b{p['rank']}-") and r["counts_public"] == "true")
            w.writerow(dict(rank=p["rank"], pmcid=p["pmcid"], doi=p["doi"], year=p["year"], journal=p["journal"],
                            field=p["field"], status=p["status"],
                            n_tests_on_counts=p["n_tests"] if p["n_tests"] is not None else nrec,
                            n_with_counts=p["n_with"] if p["n_with"] is not None else nrec_c,
                            n_recorded=nrec, note=p["note"], stratum="B"))
    print(len(ROWS), "rows;", len(PAPERS), "papers")


def ynk(label, yes, n=None, src=None, notes=None, **kw):
    """Binary variable over k groups: yes counts per group, no = n - yes. Rows: yes / no; columns: groups."""
    ns = n or _ctx["n"]
    counts = [list(yes), [b - a for a, b in zip(yes, ns)]]
    ds = f"{src or _ctx['src']}, derived: n minus yes"
    nt = "rows: yes / no (derived); columns: " + " / ".join(f"{g} (n={m})" for g, m in zip(_ctx["groups"], ns))
    if notes:
        nt += "; " + notes
    return _row(_tr(label, f"2x{len(yes)}"), counts, p_fix(kw.pop("p")), ds=ds, notes=nt, **kw)


def p_fix(p):
    return p


def expected_min(c):
    rs = [sum(r) for r in c]; cs = [sum(x) for x in zip(*c)]; n = sum(rs)
    return min(a * b / n for a in rs for b in cs)


def rule_68(c):
    n = sum(map(sum, c))
    if n < 40 or expected_min(c) < 1 or min(min(r) for r in c) <= 1:
        return "prob"
    return "chisq"


def rule_exp5(c):
    return "prob" if expected_min(c) < 5 else "chisq"
