"""certificates.json and the table of README.md from the dataset.

One JSON row per test of the 30 rows that had no certified decision before
(and the two rows of Brown's U_d^2): id, method, bounds, decision, time, and
the parameters of the call. The values are those of
data/published_tests/published_tests.json (60 s protocol of recompute.py).
Old bounds: from a copy of the JSON before the recomputation (argument 1).
Time: for the r x c tables, the wall time of table_test(max_seconds=60) in
results/runs_60s.txt (a separate run of the same calls, 6 at a time; the
dataset keeps the time of the exact call, 60 s = stopped); for the other
rows, the time of the dataset (protocol of recompute.py).

Run: python3 make_certificates.py OLD_JSON > table.md
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NEW = os.path.join(HERE, "..", "..", "..", "data", "published_tests", "published_tests.json")


def rows(path):
    return {r["id"]: r for r in json.load(open(path))["rows"]}


def bounds(r):
    e = r.get("extra") or {}
    if r.get("exact_p") is not None and r.get("exact_status") == "ok":
        return [r["exact_p"], r["exact_p"]]
    b = e.get("bounds")
    if b:
        return b
    if r.get("bound_p") is not None:
        return [0.0, r["bound_p"]]
    return None


def shape(r):
    c = r["counts"]
    if isinstance(c[0], list):
        rr = sum(1 for row in c if sum(row) > 0)
        cc = sum(1 for j in range(len(c[0])) if sum(row[j] for row in c) > 0)
        return f"{min(rr, cc)}x{max(rr, cc)}"
    return f"k={len(c)}"


def run_times():
    t = {}
    path = os.path.join(HERE, "results", "runs_60s.txt")
    if os.path.exists(path):
        for line in open(path):
            w = line.split()
            if "time" in w:
                t[w[0]] = float(w[w.index("time") + 1])
    return t


def main():
    old = rows(sys.argv[1])
    new = rows(NEW)
    rt = run_times()
    W = [r for r in old.values() if r.get("counts") is not None]
    stop = [r for r in W if (r.get("exact_status") or "") not in ("ok", "out of scope", "")]
    ids = [r["id"] for r in stop if r.get("decision_exact") is None]
    ids += [i for i in ("cvm_h-humphreys17_marriages_brown", "cvm_h-humphreys17_martins_brown") if i in new]
    certs = []
    print("| id | shape | N | approx p | old bounds | new bounds | decision at 0.05 | time (s) | methods of the bounds |")
    print("|---|---|---|---|---|---|---|---|---|")
    for i in ids:
        o, r = old[i], new[i]
        e = r.get("extra") or {}
        b, ob = bounds(r), bounds(o)
        de = r.get("decision_exact")
        dec = {True: "significant", False: "not significant", None: "undecided"}[de]
        fam = r["test_family"]
        if fam == "contingency_rxc":
            method = e.get("bound_detail") or r.get("exact_method")
            params = {"call": "exactcounts.table_test(T, 'chisq', max_seconds=60)", "threads": 1}
        else:
            method = r.get("exact_method")
            params = {"call": "exactcounts.watson_test(x, p, cells=1e8, variant='brown')" if "brown" in i
                      else "exactcounts.watson_test(x, p, cells=2e8 when the bounds of 1e8 cells contain alpha)"}
        t = rt.get(i) if fam == "contingency_rxc" else r.get("time_ours_s")
        certs.append({"id": i, "test_family": fam, "statistic": r.get("statistic_name"),
                      "statistic_value": r.get("statistic_recomputed"), "n": r.get("n"), "shape": shape(r),
                      "approx_p": r.get("approx_p"), "old_bounds": ob, "bounds": b, "alpha": r.get("alpha"),
                      "decision": de, "decision_from": e.get("decision_exact_from"),
                      "exact_status": r.get("exact_status"), "time_s": t, "time_exact_call_s": r.get("time_ours_s"),
                      "method": method, "parameters": params})
        fmt = lambda v: "-" if v is None else f"{v:.3g}"
        fb = lambda v: "-" if not v else f"[{v[0]:.3g}, {v[1]:.3g}]"
        short = (method or "").replace("rxc-bound ", "").replace("exactcounts.", "")
        if fam != "contingency_rxc":
            pm = e.get("method_package", "")
            short = ("Watson grid, 2e8 cells" if "brown" not in i else
                     "Brown: lists of the Watson chain (exact)" if "list" in pm else "Brown: upper bound from Watson's U^2")
        print(f"| {i} | {shape(r)} | {r.get('n')} | {fmt(r.get('approx_p'))} | {fb(ob)} | {fb(b)} | {dec} | "
              f"{'-' if t is None else f'{t:.1f}'} | {short} |")
    with open(os.path.join(HERE, "certificates.json"), "w") as fh:
        for c in certs:
            fh.write(json.dumps(c, sort_keys=True) + "\n")
    n_dec = sum(1 for c in certs if c["decision"] is not None)
    print(f"\n{n_dec} of {len(certs)} rows have a certified decision", file=sys.stderr)


if __name__ == "__main__":
    main()
