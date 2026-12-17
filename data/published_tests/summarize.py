#!/usr/bin/env python3
"""Write summary.md (key numbers) from published_tests.json."""
import json, os, statistics
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "published_tests.json")))
SIZE = [r for r in D["rows"] if r.get("counts_public") is False]   # size and method only, no counts
R = [r for r in D["rows"] if r.get("counts_public") is not False]
RANDOM = {"genetics", "ecology", "medicine", "economics",
          "genetics_h", "medicine_h", "ecology_h", "psych_h", "econ_h", "vetagri_h", "dentsport_h"}
TARGETED = {"infeasible", "ext_large", "ext_smallp", "ext_ordinal", "other_algorithms"}
OK = lambda r: r["exact_status"] == "ok"


def q(v, f=0.5):
    v = sorted(v)
    if not v: return None
    i = (len(v) - 1) * f; lo = int(i); hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (i - lo)


def fp(v):
    return "-" if v is None else f"{v:.3g}"


def fmt_t(t):
    if t is None: return "-"
    if t < 1e-3: return f"{t * 1e6:.0f} us"
    if t < 1: return f"{t * 1e3:.1f} ms"
    return f"{t:.1f} s"


L = ["# Summary of published_tests", "", f"Generated from published_tests.json ({D['meta']['generated']}). "
     "All numbers are recomputed by `summarize.py`.", ""]
aud = Counter(r["audit"] for r in R)
fam = Counter(r["test_family"] for r in R)
L += [f"- Rows: **{len(R)}** tests from **{len({r['doi'] for r in R})}** papers; "
      f"duplicates removed: {len(D['meta']['duplicates_removed'])}.",
      "- By audit: " + ", ".join(f"{k} {v}" for k, v in sorted(aud.items())) + ".",
      "- By test family: " + ", ".join(f"{k} {v}" for k, v in sorted(fam.items())) + ".",
      f"- Tests not in the paper (auditor checks): {sum(1 for r in R if r['in_paper'] is False)}.",
      f"- Rows without public counts (counts_public = false; size, method and tool times on a synthetic table of "
      f"that size): **{len(SIZE)}** tests from **{len({r['doi'] for r in SIZE})}** papers. "
      "All other numbers below use only the rows with counts.",
      f"- Rows with counts rebuilt (not all transcribed, column counts_rebuilt; not checked): {sum(1 for r in R if r.get('counts_rebuilt') is True)}.",
      f"- Rows where the computation did not finish or failed: "
      f"{sum(1 for r in R if (r['extra'] or {}).get('compute_error'))}.", ""]

# per-audit table
def stt(r): return (r["existing_exact_status"] or "").split(" (")[0].split(":")[0]
L += ["## Key numbers by audit", "",
      "Field audits (genetics, ecology, medicine, economics and the seven *_h audits of 2006-2023) come from field keyword searches; the other audits are targeted "
      "searches for hard cases and are not a sample of the literature (README).", "",
      "| audit | type | rows | papers | approx vs exact decision differs | reported vs exact differs (approx / reporting error / other) | reporting errors | ours timeout > 60 s | existing tool not ok | median time ours | median time existing (ok) |",
      "|---|---|---|---|---|---|---|---|---|---|---|"]
order = ["genetics", "ecology", "medicine", "economics", "infeasible", "ext_large", "ext_smallp", "ext_ordinal", "other_algorithms"]
for a in [a for a in order if a in aud] + sorted(set(aud) - set(order)):
    rs = [r for r in R if r["audit"] == a]
    cz = Counter(r["decision_change_cause"] for r in rs)
    to = [r["time_ours_s"] for r in rs if r["time_ours_s"] is not None and OK(r)]
    te = [r["time_existing_exact_s"] for r in rs if r["time_existing_exact_s"] is not None and stt(r) == "ok"]
    bad = sum(1 for r in rs if stt(r) not in ("ok", "no exact tool", ""))
    L += [f"| {a} | {'field' if a in RANDOM else 'targeted'} | {len(rs)} | {len({r['doi'] for r in rs})} | {sum(1 for r in rs if r['decision_change'])} | "
          f"{cz.get('approximation', 0)} / {cz.get('reporting_error', 0)} / {cz.get('other', 0)} | {sum(1 for r in rs if r['reporting_error'] is True)} | "
          f"{sum(1 for r in rs if r['exact_status'] == 'timeout > 60 s')} | {bad} | {fmt_t(q(to))} | {fmt_t(q(te))} |"]
L += [""]
for title, sel in [("field audits (2024-2026 and *_h of 2006-2023)", lambda r: r["audit"] in RANDOM),
                   ("targeted searches (infeasible, ext_*, other_algorithms)", lambda r: r["audit"] not in RANDOM)]:
    if not any(sel(r) for r in R): continue
    rows = [r for r in R if sel(r) and r["test_family"] != "power"]
    L += [f"## Decisions: {title}", ""]
    rows_all = [r for r in R if sel(r)]
    L += [f"- Rows: {len(rows_all)}; papers: {len({r['doi'] for r in rows_all})}; exact p computed: {sum(1 for r in rows_all if OK(r))}; "
          f"our tool stopped at 60 s: {sum(1 for r in rows_all if r['exact_status'] == 'timeout > 60 s')} "
          f"(certified bound recorded: {sum(1 for r in rows_all if r['bound_p'] is not None)}); out of scope (r x c, r >= 3): "
          f"{sum(1 for r in rows_all if r['exact_status'] == 'out of scope')}."]
    ch = [r for r in rows if r["decision_change"]]
    L += [f"- p-value rows with approximate and exact p: {sum(1 for r in rows if r['decision_change'] is not None)}.",
          f"- Approximate p and exact p on different sides of alpha (decision_change): **{len(ch)}**"
          + (": " + ", ".join(f"{r['id']} (approx {fp(r['approx_p'])}, exact {fp(r['exact_p'])}, bound {fp(r['bound_p'])})" for r in ch) if ch else "") + "."]
    cz = Counter(r["decision_change_cause"] for r in rows if r["decision_change_cause"])
    L += [f"- Reported conclusion vs exact conclusion, rows with a reported decision: {sum(cz.values())}; "
          f"same: {cz.get('none', 0)}; changed by cause: approximation {cz.get('approximation', 0)}, "
          f"reporting error {cz.get('reporting_error', 0)}, other {cz.get('other', 0)}."]
    for c in ("approximation", "reporting_error", "other"):
        ids = [f"{r['id']} (reported {r['reported_p'] or r['reported_significant']}, exact {fp(r['exact_p'])})" for r in rows if r["decision_change_cause"] == c]
        if ids: L += [f"  - {c}: " + "; ".join(ids)]
    re_ = [r for r in rows if r["reporting_error"] is True]
    L += [f"- Reporting errors (reported statistic or p does not match the counts): **{len(re_)}** "
          f"in {len({r['doi'] for r in re_})} papers; not checkable: {sum(1 for r in rows if r['reporting_error'] is None)}.", ""]

# approximation error
rows = [r for r in R if r["test_family"] != "power" and r["exact_over_approx"]]
ratios = [r["exact_over_approx"] for r in rows]
L += ["## Size of the approximation error (exact p / approximate p)", "",
      f"- Rows: {len(ratios)}. Median ratio {q(ratios):.3f}; 10th to 90th percentile {q(ratios, .1):.3f} to {q(ratios, .9):.3f}; "
      f"min {min(ratios):.3g}, max {max(ratios):.3g}.",
      f"- Ratio outside [0.8, 1.25]: {sum(1 for v in ratios if v < 0.8 or v > 1.25)}; outside [0.5, 2]: "
      f"{sum(1 for v in ratios if v < 0.5 or v > 2)}.", ""]
pw = [r for r in R if r["test_family"] == "power" and r["exact_p"] is not None]
if pw:
    L += ["## Power calculations", "",
          "| id | reported | noncentral chi-square | exact (one-cell alt.) | exact (linear alt.) |", "|---|---|---|---|---|"]
    for r in pw:
        L += [f"| {r['id']} | {r['reported_p']} | {r['approx_p']:.4f} | {r['exact_p']:.4f} | {r['extra'].get('exact_power_linear_alt', float('nan')):.4f} |"]
    L += [""]

# timing
L += ["## Time per exact p-value", "", "| test family | rows | ours median | ours max | existing tool | existing ok | existing median (ok rows) | existing max | existing not ok |",
      "|---|---|---|---|---|---|---|---|---|"]
for f in sorted(fam):
    rs = [r for r in R if r["test_family"] == f]
    to = [r["time_ours_s"] for r in rs if r["time_ours_s"] is not None]
    te = [r["time_existing_exact_s"] for r in rs if r["time_existing_exact_s"] is not None and r["existing_exact_status"] == "ok"]
    tools = sorted({(r["existing_exact_tool"] or "-").split(" (")[0] for r in rs})
    bad = Counter((r["existing_exact_status"] or "-").split(" (")[0].split(":")[0] for r in rs if r["existing_exact_status"] != "ok")
    L += [f"| {f} | {len(rs)} | {fmt_t(q(to))} | {fmt_t(max(to) if to else None)} | {', '.join(tools)} | {len(te)} | {fmt_t(q(te))} | "
          f"{fmt_t(max(te) if te else None)} | {', '.join(f'{k} {v}' for k, v in bad.items()) or '-'} |"]
sp = [r["speedup_existing_over_ours"] for r in R if r["speedup_existing_over_ours"] and r["existing_exact_status"] == "ok"]
if sp:
    L += ["", f"- Existing tool time / our time (rows where both finished and agree): median {q(sp):.1f}x, "
          f"range {min(sp):.2g}x to {max(sp):.3g}x (R timings include R call overhead, see README)."]
slow = sorted([r for r in R if r["time_ours_s"]], key=lambda r: -r["time_ours_s"])[:5]
L += ["- Slowest rows (ours): " + "; ".join(f"{r['id']} k={r['k']} n={r['n']}: {fmt_t(r['time_ours_s'])}" for r in slow) + "."]
st = Counter((r["existing_exact_status"] or "-").split(" (")[0].split(":")[0] for r in R)
L += ["- Existing exact tool status over all rows: " + ", ".join(f"{k} {v}" for k, v in st.most_common()) + ".", ""]
err = [r for r in R if (r["extra"] or {}).get("compute_error")]
if err:
    L += ["## Rows not fully computed", ""] + [f"- {r['id']}: {r['extra']['compute_error']}" for r in err] + [""]
ALL = order
miss = [a for a in ALL if a not in aud]
L += ["## Status", "", "- Audits merged: " + ", ".join(a for a in ALL if a in aud) + ".",
      "- Audits not merged yet: " + (", ".join(miss) if miss else "none") + ". Add one with "
      "`python3 recompute.py --add <folder> --jobs 8 && python3 summarize.py` (README, 'Adding an audit').", ""]
open(os.path.join(HERE, "summary.md"), "w").write("\n".join(L))
print("\n".join(L))
