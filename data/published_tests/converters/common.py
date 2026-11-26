"""Helpers shared by the converters: input schema, parsing of reported values,
DOI metadata from Crossref (cached), writing inputs/<audit>.csv and excluded/<audit>.csv."""
import csv, json, math, os, re, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
import os as _os
# raw audit tables (one per targeted search), as the auditors wrote them
PROTOCOL = _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))), "protocol")
CACHE = os.path.join(HERE, "crossref_cache.json")
INPUT_COLS = ["id", "audit", "field", "doi", "citation", "journal", "year", "test_family",
              "test_reported", "software_reported", "method_reported", "in_paper", "counts",
              "null_probs", "power_params", "test_params", "exact_stat", "alternative", "alpha",
              "reported_statistic", "reported_p", "reported_significant", "data_source", "reconstruction_note",
              "reporting_error_manual", "reporting_error_note", "notes"]
BENFORD = [math.log10(1 + 1 / d) for d in range(1, 10)]


def row(**kw):
    r = {c: "" for c in INPUT_COLS}
    r.update({"alpha": 0.05, "in_paper": "true", "alternative": "two-sided"})
    for k, v in kw.items():
        assert k in INPUT_COLS, k
        r[k] = v
    return r


_cache = None


def crossref(doi):
    """First author surname, journal, year of a DOI (Crossref; cached; None if not found)."""
    global _cache
    if _cache is None:
        _cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    d = doi.lower().strip()
    if d not in _cache:
        try:
            req = urllib.request.Request("https://api.crossref.org/works/" + d, headers={"User-Agent": "dataset-check/1.0"})
            m = json.load(urllib.request.urlopen(req, timeout=30))["message"]
            au = (m.get("author") or [{}])[0]
            yr = (m.get("issued", {}).get("date-parts") or [[None]])[0][0]
            _cache[d] = {"author": au.get("family") or au.get("name"), "journal": (m.get("container-title") or [None])[0], "year": yr,
                         "title": (m.get("title") or [None])[0]}
        except Exception as e:
            _cache[d] = {"error": str(e)[:100]}
        json.dump(_cache, open(CACHE, "w"), indent=0, ensure_ascii=False)
    return _cache[d]


def meta(r):
    """Fill citation/journal/year from Crossref; keep audit values when Crossref has none.
    Returns a note when the audit and Crossref disagree on the year."""
    m = crossref(r["doi"])
    note = ""
    if "error" in m:
        return "DOI not found in Crossref"
    if m.get("author"):
        r["citation"] = f"{m['author']} et al. {m.get('year') or r['year']}"
    r["journal"] = m.get("journal") or r["journal"]
    if m.get("year"):
        if r["year"] and str(r["year"]) != str(m["year"]):
            note = f"year {r['year']} in the audit, {m['year']} in Crossref (Crossref kept)"
        r["year"] = m["year"]
    return note


STAT_RE = re.compile(r"(chi2|χ2|χ²|X2|G|Z|z|U|D|d)\s*(\(\d+\))?\s*=\s*(-?\d*\.?\d+)")
P_RE = re.compile(r"(?<![A-Za-z])[Pp]\s*(=|<|>|≤|≥)\s*(\d*\.?\d+(?:\s*[eE]\s*[-−]?\d+)?)")


def parse_reported(text):
    """-> (reported_statistic, reported_p, reported_significant, alpha) from a free text."""
    t = text or ""
    st = ""
    m = STAT_RE.search(t)
    if m:
        name = {"chi2": "X2", "χ2": "X2", "χ²": "X2", "z": "Z", "d": "D"}.get(m.group(1), m.group(1))
        st = f"{name}={m.group(3)}"
    rp = ""
    m = P_RE.search(t)
    if m:
        op = {"≤": "<", "≥": ">"}.get(m.group(1), m.group(1))
        rp = ("" if op == "=" else op) + m.group(2).replace(" ", "").replace("−", "-")
    sig, alpha = "", 0.05
    if "***" in t and "1%" in t:
        sig, alpha = "true", 0.01
    elif "99% significant" in t:
        sig, alpha = "true", 0.01
    elif "rejects at conventional" in t:
        sig = "true"
    return st, rp, sig, alpha


def write(audit, rows, excluded):
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids)), "duplicate id"
    os.makedirs(os.path.join(ROOT, "inputs"), exist_ok=True); os.makedirs(os.path.join(ROOT, "excluded"), exist_ok=True)
    with open(os.path.join(ROOT, "inputs", audit + ".csv"), "w", newline="") as f:
        w = csv.DictWriter(f, INPUT_COLS); w.writeheader(); w.writerows(rows)
    with open(os.path.join(ROOT, "excluded", audit + ".csv"), "w", newline="") as f:
        w = csv.DictWriter(f, ["audit", "doi", "test_reported", "reason"]); w.writeheader(); w.writerows(excluded)
    print(f"{audit}: {len(rows)} rows, {len(excluded)} excluded")
