"""Summary of results/pair.jsonl (part a) and results/bounds.jsonl (part b).

Writes results/summary.json (read by paper/scripts/review5_tables_numbers.py),
results/pair_table.csv, results/bounds_table.csv, and prints the tables.

Each point is the median over the cases (seeds) that ended (status ok) at
this N; a point needs all the cases of its series. Fitted exponent of N: least
squares of log(value) on log(N) over the last FIT points of the series.
"""
import csv
import json
import math
import os
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
FIT = 4
NCASES = int(os.environ.get("NCASES", 3))
SETTINGS = {0: "both", 1: "no lower bound", 2: "no upper bound", 3: "neither"}


def load(name):
    p = os.path.join(RES, name)
    return [json.loads(line) for line in open(p)] if os.path.exists(p) else []


def med(v):
    return float(np.median(v))


def slope(ns, vs):
    if len(ns) < 2:
        return None
    x, y = np.log(np.asarray(ns, float)), np.log(np.maximum(np.asarray(vs, float), 1e-12))
    return float(np.polyfit(x, y, 1)[0])


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# ------------------------------------------------------------------ part a
def part_a():
    rows = load("pair.jsonl")
    by = defaultdict(lambda: defaultdict(dict))  # (k, stat, level) -> n -> seed -> method -> d
    for d in rows:
        if d["status"] == "ok":
            by[(d["k"], d["stat"], d["level"])][d["n"]].setdefault(d["seed"], {})[d["method"]] = d
    out, table, pdiff = {}, [], []
    for (k, stat, level), ns in sorted(by.items()):
        pts = []
        for n in sorted(ns):
            cs = [c for c in ns[n].values() if "bypass" in c and "mitm" in c]
            for c in cs:
                pdiff.append(dict(k=k, stat=stat, level=level, n=n, rel=rel(c["bypass"]["p"], c["mitm"]["p"])))
            if len(cs) < NCASES:
                continue
            tb, tm = med([c["bypass"]["t"] for c in cs]), med([c["mitm"]["t"] for c in cs])
            pts.append(dict(n=n, t_bypass=tb, t_mitm=tm, ratio=tb / tm,
                            ratio_cases=[c["bypass"]["t"] / c["mitm"]["t"] for c in cs],
                            work_bypass=med([c["bypass"]["work"] for c in cs]),
                            work_mitm=med([c["mitm"]["work"] for c in cs]),
                            p=med([c["mitm"]["p"] for c in cs])))
        last = pts[-FIT:]
        ex = {q: slope([p["n"] for p in last], [p[q] for p in last])
              for q in ("t_bypass", "t_mitm", "work_bypass", "work_mitm")}
        # smallest N from which one method is faster at every larger N (all the cases)
        def from_n(faster):
            n0 = None
            for p in reversed(pts):
                if all(faster(r) for r in p["ratio_cases"]):
                    n0 = p["n"]
                else:
                    break
            return n0
        key = f"{k}|{stat}|{level:g}"
        out[key] = dict(points=pts, exponents=ex, fit_n=[last[0]["n"], last[-1]["n"]] if last else None,
                        mitm_faster_from=from_n(lambda r: r > 1), bypass_faster_from=from_n(lambda r: r < 1),
                        ratio_last=pts[-1]["ratio"] if pts else None, n_last=pts[-1]["n"] if pts else None,
                        ratio_big=med([p["ratio"] for p in pts if p["n"] >= 65536]) if pts else None)
        for p in pts:
            table.append(dict(k=k, stat=stat, level=level, n=p["n"], t_bypass=p["t_bypass"], t_mitm=p["t_mitm"],
                              ratio=p["ratio"], work_bypass=p["work_bypass"], work_mitm=p["work_mitm"], p=p["p"]))
    first_bad = min((d["n"] for d in pdiff if d["rel"] > 1e-9), default=None)
    n_agree = first_bad // 2 if first_bad else None  # all the pairs up to this N agree within 1e-9
    big = [d["rel"] for d in pdiff if n_agree and d["n"] > n_agree]
    agree = dict(n_agree=n_agree, max_rel_above=max(big) if big else None, first_n_above_1e9=first_bad,
                 worst=max(pdiff, key=lambda d: d["rel"]) if pdiff else None, pairs=len(pdiff),
                 max_rel_by=dict((f"{k}|{st}", max(d["rel"] for d in pdiff if (d["k"], d["stat"]) == (k, st)))
                                 for k, st in sorted({(d["k"], d["stat"]) for d in pdiff})))
    # calls of meet in the middle that stopped at the memory limit (a bound, not an exact p), with
    # the time of the bypass on the same table
    byp = {(d["k"], d["stat"], d["level"], d["seed"], d["n"]): d for d in rows if d["method"] == "bypass"}
    stops = []
    for d in rows:
        if d["method"] != "bypass" and d["status"] == "inexact":
            b = byp[(d["k"], d["stat"], d["level"], d["seed"], d["n"])]
            stops.append(dict(k=d["k"], stat=d["stat"], level=d["level"], seed=d["seed"], n=d["n"], t_mitm=d["t"],
                              bound_how=d["method"], t_bypass=b["t"], bypass_status=b["status"]))
    agree["mitm_memory_stops"] = stops
    return out, table, agree


# ------------------------------------------------------------------ part b
def part_b():
    rows = load("bounds.jsonl")
    by = defaultdict(lambda: defaultdict(dict))  # (shape, stat, level, bounds) -> n -> seed -> d
    for d in rows:
        by[(tuple(d["shape"]), d["stat"], d["level"], d["bounds"])][d["n"]][d["seed"]] = d
    out, table, pdiff = {}, [], []
    ref = {}  # (shape, stat, level, seed, n) -> p of the default
    for (sh, st, lv, bo), ns in by.items():
        if bo == 0:
            for n, cs in ns.items():
                for sd, d in cs.items():
                    if d["status"] == "ok":
                        ref[(sh, st, lv, sd, n)] = d["p"]
    for (sh, st, lv, bo), ns in sorted(by.items()):
        pts, stops = [], []
        for n in sorted(ns):
            cs = list(ns[n].values())
            for d in cs:
                if d["status"] != "ok":
                    stops.append(dict(n=n, seed=d["seed"], status=d["status"], t=d.get("t_first", d.get("wall"))))
                elif bo and (sh, st, lv, d["seed"], n) in ref:
                    pdiff.append(rel(d["p"], ref[(sh, st, lv, d["seed"], n)]))
            ok = [d for d in cs if d["status"] == "ok"]
            if len(ok) < NCASES:
                continue
            pts.append(dict(n=n, t=med([d["t"] for d in ok]), entries=med([d["entries_total"] for d in ok]),
                            entries_max=med([d["entries_max"] for d in ok]), nodes=med([d["nodes"] for d in ok]),
                            trans=med([d["ntrans"] for d in ok]), work=med([d["work"] for d in ok]),
                            p=med([d["p"] for d in ok])))
        last = pts[-FIT:]
        ex = {q: slope([p["n"] for p in last], [p[q] for p in last]) for q in ("t", "entries", "nodes", "trans", "work")}
        key = f"{sh[0]}x{sh[1]}|{st}|{lv:g}|{bo}"
        out[key] = dict(shape=list(sh), stat=st, level=lv, bounds=bo, setting=SETTINGS[bo], points=pts, exponents=ex,
                        fit_n=[last[0]["n"], last[-1]["n"]] if last else None, n_max=pts[-1]["n"] if pts else None,
                        stops=stops)
        for p in pts:
            table.append(dict(shape=f"{sh[0]}x{sh[1]}", stat=st, level=lv, bounds=bo, setting=SETTINGS[bo], **p))
    # factors against the default, at the largest N that both settings reached
    fac = {}
    for key, v in out.items():
        sh, st, lv, bo = key.split("|")
        if bo == "0":
            continue
        base = out.get(f"{sh}|{st}|{lv}|0")
        if not base:
            continue
        bp = {p["n"]: p for p in base["points"]}
        common = [p for p in v["points"] if p["n"] in bp]
        if not common:
            continue
        p = common[-1]
        b = bp[p["n"]]
        fac[key] = dict(n=p["n"], time=p["t"] / b["t"], entries=p["entries"] / max(b["entries"], 1),
                        nodes=p["nodes"] / max(b["nodes"], 1), trans=p["trans"] / max(b["trans"], 1),
                        work=p["work"] / max(b["work"], 1), n_max=v["n_max"], n_max_default=base["n_max"])
    agree = dict(max_rel=max(pdiff) if pdiff else None, pairs=len(pdiff))
    # the upper bound, call by call: setting 2 against setting 0 (same case and N)
    ref0 = {(tuple(d["shape"]), d["stat"], d["level"], d["seed"], d["n"]): d for d in rows
            if d["bounds"] == 0 and d["status"] == "ok"}
    pairs = [(d, ref0[k]) for d in rows if d["bounds"] == 2 and d["status"] == "ok"
             and (k := (tuple(d["shape"]), d["stat"], d["level"], d["seed"], d["n"])) in ref0]
    qs = ("work", "entries_total", "nodes", "ntrans")
    agree["upper_calls"] = dict(
        calls=len(pairs), changed=sum(1 for d, b in pairs if any(d[q] != b[q] for q in qs)),
        **{f"max_{q}": max(d[q] / max(b[q], 1) for d, b in pairs) for q in qs})
    return out, table, fac, agree


def write_csv(name, rows):
    if not rows:
        return
    with open(os.path.join(RES, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    a, ta, agree_a = part_a()
    b, tb, fac, agree_b = part_b()
    write_csv("pair_table.csv", ta)
    write_csv("bounds_table.csv", tb)
    json.dump(dict(pair=a, pair_agree=agree_a, bounds=b, bounds_factor=fac, bounds_agree=agree_b),
              open(os.path.join(RES, "summary.json"), "w"), indent=1)
    print("== part a: bypass / mitm (median over the cases)")
    for key, v in a.items():
        if not v["points"]:
            continue
        e = v["exponents"]
        print(f"{key}: N up to {v['n_last']}, ratio at the last N {v['ratio_last']:.2f}, mitm faster from N = "
              f"{v['mitm_faster_from']}, bypass faster from N = {v['bypass_faster_from']}; exponents (N {v['fit_n']}): "
              + ", ".join(f"{q} {x:.2f}" for q, x in e.items() if x is not None))
        for p in v["points"]:
            print(f"   N={p['n']:>8}  bypass {p['t_bypass']:.3g} s  mitm {p['t_mitm']:.3g} s  ratio {p['ratio']:.2f}  "
                  f"work {p['work_bypass']:.3g} / {p['work_mitm']:.3g}")
    print("p agreement:", agree_a)
    print("== part b")
    for key, v in b.items():
        if not v["points"]:
            print(f"{key} ({v['setting']}): no point with all the cases; stops: {v['stops']}")
            continue
        e = v["exponents"]
        print(f"{key} ({v['setting']}): N up to {v['n_max']}, exponents (N {v['fit_n']}): "
              + ", ".join(f"{q} {x:.2f}" for q, x in e.items() if x is not None)
              + (f"; stops: {sorted(set((s['n'], s['status']) for s in v['stops']))}" if v["stops"] else ""))
        for p in v["points"]:
            print(f"   N={p['n']:>7}  t {p['t']:.3g} s  entries {p['entries']:.3g} (max {p['entries_max']:.3g})  "
                  f"nodes {p['nodes']:.3g}  trans {p['trans']:.3g}  work {p['work']:.3g}")
    print("factors (setting / both, at the largest common N):")
    for key, f in fac.items():
        print(f"   {key}: N={f['n']} time x{f['time']:.3g} entries x{f['entries']:.3g} nodes x{f['nodes']:.3g} "
              f"trans x{f['trans']:.3g}; N max {f['n_max']} against {f['n_max_default']}")
    print("p agreement:", agree_b)


if __name__ == "__main__":
    main()
