"""Tables and fits of the three measurements: reads results/*.jsonl, writes
results/summary.json (used by paper/scripts/review4_numbers.py) and
results/summary.md.
usage: python3 analyze.py
"""
import json
import math
import statistics as st
from collections import defaultdict
from pathlib import Path

RES = Path(__file__).resolve().parent / "results"
OUT, MD = {}, []


def rows(name):
    return [json.loads(x) for x in open(RES / f"{name}.jsonl")]


def slope(pts):
    """Least squares slope of log y on log x."""
    pts = [(math.log(x), math.log(y)) for x, y in pts if y and y > 0]
    if len(pts) < 3:
        return None
    mx, my = st.mean(x for x, _ in pts), st.mean(y for _, y in pts)
    return sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)


def fmt(v, d=2):
    if v is None:
        return "-"
    if v and (abs(v) >= 1e4 or abs(v) < 1e-2):
        return f"{v:.2g}"
    return f"{v:.{d}f}"


def table(head, body):
    MD.append("| " + " | ".join(head) + " |")
    MD.append("|" + "---|" * len(head))
    for b in body:
        MD.append("| " + " | ".join(str(x) for x in b) + " |")
    MD.append("")


# ------------------------------------------------------------ 1: tails
# Reasons of a sum of a tail from its end (make_counted.py): first = no tail to
# update, jump = the update is longer than the last sum, edge = a step leaves
# the support, error = the bound of the rounding error, tiny = below 1e-270.
KINDS = ("first", "jump", "edge", "error", "tiny")
SMALL, LARGE = 1e-8, 0.5  # targets of the fits and of the ratio of the costs


def chi2_quantile(df, p):
    """x with P(chi2(df) >= x) = p (bisection on the upper regularized gamma)."""
    a = df / 2

    def upper(x):  # Q(a, x / 2)
        z = x / 2
        if z < a + 1:  # series of P(a, z)
            t = s = 1 / a
            for i in range(1, 1000):
                t *= z / (a + i)
                s += t
                if t < s * 1e-16:
                    break
            return 1 - s * math.exp(-z + a * math.log(z) - math.lgamma(a))
        b, c, d = z + 1 - a, 1e300, 1 / (z + 1 - a)  # continued fraction of Q(a, z)
        h = d
        for i in range(1, 1000):
            an = -i * (i - a)
            b += 2
            d = 1 / (an * d + b)
            c = b + an / c
            h *= d * c
            if abs(d * c - 1) < 1e-15:
                break
        return math.exp(-z + a * math.log(z) - math.lgamma(a)) * h
    lo, hi = 0.0, 10.0
    while upper(hi) > p:
        hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if upper(mid) > p else (lo, mid)
    return lo


def spread(v):
    v = [x for x in v if x is not None]
    return dict(median=st.median(v), lo=min(v), hi=max(v)) if v else None


def tails():
    time = {(r["family"], r["shape"], r["stat"], r["target"], r["n"]): r for r in rows("tails_time")}
    count = {(r["family"], r["shape"], r["stat"], r["target"], r["n"]): r for r in rows("tails_count")}
    worst = 0.0
    for r in list(time.values()) + list(count.values()):
        if r["p_direct"] > 0:
            worst = max(worst, abs(r["p"] / r["p_direct"] - 1))
    MD.append("## 1. Direct sum of the tail\n")
    MD.append(f"Largest relative difference of p, updates against the direct sums: {worst:.1e}.\n")
    OUT["tails"] = {"worst_update_vs_direct": worst}
    for fam, k in (("mn", 3), ("mn", 4), ("t23", 3)):
        name = f"{fam}{k}" if fam == "mn" else fam
        keys = sorted(key for key in count if key[0] == fam and count[key]["k"] == k)
        D = []
        for key in keys:
            c, t = count[key], time.get(key, {})
            u, dr = c["update"], c.get("direct", {})
            walk = u["rows"] + u["nodes"]
            D.append(dict(series=key[1:3], target=key[3], n=key[4], p=c["p"], rows=u["rows"], walk=walk,
                          calls=u["calls"], steps=u["steps"], sums={x: u["sums_" + x] for x in KINDS},
                          terms=u["steps"] + sum(u["terms_" + x] for x in KINDS), direct_terms=dr.get("direct_terms"),
                          t=(t["t_setup"] + t["t_update"]) if t else None,
                          t_direct=(t["t_setup"] + t["t_direct"]) if t and t["t_direct"] > 0 else None))
        G = {"k": k, "series": len({d["series"] for d in D}), "cases": len(D),
             "n_range": [min(d["n"] for d in D), max(d["n"] for d in D)]}
        # (a) update steps per row
        G["steps_per_row"] = spread([d["steps"] / d["rows"] for d in D])
        G["steps_per_call"] = spread([d["steps"] / d["walk"] for d in D])
        # (b) sums of a tail from its end, by reason
        tot_rows = sum(d["rows"] for d in D)
        G["sums"] = {"calls": sum(d["calls"] for d in D), "rows": tot_rows,
                     **{x: sum(d["sums"][x] for d in D) for x in KINDS}}
        G["sums_per_1000_rows"] = {x: 1000 * G["sums"][x] / tot_rows for x in KINDS}
        # terms: update steps, and terms of the sums from the end by reason
        G["terms"] = {"steps": sum(d["steps"] for d in D),
                      **{x: sum(count[key]["update"]["terms_" + x] for key in keys) for x in KINDS}}
        # (c) exponents of n at p near 1e-8, n from 1e4
        ex = defaultdict(list)
        nmax = defaultdict(int)
        for ser in sorted({d["series"] for d in D}):
            w = sorted((d for d in D if d["series"] == ser and d["target"] == SMALL and d["n"] >= 1e4), key=lambda d: d["n"])
            for q in ("t", "t_direct", "terms", "direct_terms", "rows", "walk"):
                pts = [(d["n"], d[q]) for d in w if d[q]]
                s_ = slope(pts)
                if s_ is not None:
                    ex[q].append(s_)
                    nmax[q] = max(nmax[q], max(x for x, _ in pts))
        names = {"t": "time_update", "t_direct": "time_direct", "terms": "terms_update", "direct_terms": "terms_direct",
                 "rows": "rows", "walk": "rows_and_nodes"}
        G["exponents"] = {names[q]: dict(spread(v), n_max=nmax[q]) for q, v in ex.items()}
        # (d) a small p against p near 0.5: the same series and n
        half = 0.5 * (k - 2) if fam == "mn" else 0.5
        fac = defaultdict(lambda: defaultdict(list))
        for d in D:
            if d["target"] != SMALL:
                continue
            b = next((e for e in D if e["series"] == d["series"] and e["n"] == d["n"] and e["target"] == LARGE), None)
            if not b:
                continue
            f = fac[d["n"]]
            f["predicted"].append(((1 + math.log(1 / d["p"])) / (1 + math.log(1 / b["p"]))) ** half)
            # the square of the radius of {T < t} is about the chi-square quantile of p (k - 1 or 2
            # degrees of freedom): the number of rows follows its power (k - 2) / 2
            df = k - 1 if fam == "mn" else 2
            f["chi2"].append((chi2_quantile(df, d["p"]) / chi2_quantile(df, b["p"])) ** half)
            f["rows"].append(d["walk"] / b["walk"])
            f["terms"].append(d["terms"] / b["terms"])
            if d["t"] and b["t"]:
                f["time"].append(d["t"] / b["t"])
        G["p_factor"] = {"small": SMALL, "large": LARGE, "power": half,
                         "by_n": {str(n): {q: st.median(v) for q, v in f.items()} for n, f in sorted(fac.items())},
                         **{q: spread([x for f in fac.values() for x in f[q]]) for q in ("predicted", "chi2", "rows", "terms", "time")}}
        # table by n
        by_n = {}
        for n in sorted({d["n"] for d in D}):
            w = [d for d in D if d["n"] == n]
            s1 = [d for d in w if d["target"] == SMALL]
            sl = [d for d in w if d["target"] == LARGE]
            med = lambda v: st.median(v) if v else None
            by_n[str(n)] = dict(cases=len(w), steps_per_row=med([d["steps"] / d["rows"] for d in w]),
                                sums_per_1000_rows=1000 * sum(sum(d["sums"].values()) for d in w) / sum(d["rows"] for d in w),
                                t_small=med([d["t"] for d in s1 if d["t"]]), t_large=med([d["t"] for d in sl if d["t"]]),
                                t_direct_small=med([d["t_direct"] for d in s1 if d["t_direct"]]),
                                ns_per_row_small=med([1e9 * d["t"] / d["walk"] for d in s1 if d["t"]]))
        G["by_n"] = by_n
        OUT["tails"][name] = G
        # markdown
        what = {"mn3": "multinomial, k = 3 (rows)", "mn4": "multinomial, k = 4 (rows)", "t23": "2 x 3 tables"}[name]
        MD.append(f"### {what}: {G['series']} series, {G['cases']} cases, n from {G['n_range'][0]} to {G['n_range'][1]}\n")
        MD.append(f"Update steps per row: median {G['steps_per_row']['median']:.2f} ({G['steps_per_row']['lo']:.2f} to "
                  f"{G['steps_per_row']['hi']:.2f}); per row or loop node: {G['steps_per_call']['median']:.2f}.\n")
        MD.append(f"Tails summed again from their end, of {G['sums']['calls']} tails asked in {G['sums']['rows']} rows: "
                  + ", ".join(f"{x} {G['sums'][x]}" for x in KINDS) + ". Terms: " + ", ".join(
                      f"{x} {v}" for x, v in G["terms"].items()) + ".\n")
        table(["n", "cases", "steps per row", "sums from the end per 1000 rows", f"time, p near {SMALL:g} (s)",
               f"time, p near {LARGE:g} (s)", f"direct, p near {SMALL:g} (s)", f"ns per row, p near {SMALL:g}"],
              [[n, r["cases"], fmt(r["steps_per_row"]), fmt(r["sums_per_1000_rows"], 3), fmt(r["t_small"]), fmt(r["t_large"]),
                fmt(r["t_direct_small"]), fmt(r["ns_per_row_small"], 0)] for n, r in by_n.items()])
        table([f"fitted exponent of n, p near {SMALL:g}, n >= 1e4", "median", "lowest", "highest", "largest n"],
              [[q, f"{v['median']:.2f}", f"{v['lo']:.2f}", f"{v['hi']:.2f}", v["n_max"]] for q, v in G["exponents"].items()])
        pf = G["p_factor"]
        table([f"n: p near {SMALL:g} / p near {LARGE:g}", "time", "rows", "terms", f"((1 + log 1/p) ratio)^{half:g}",
               f"(chi-square quantile ratio)^{half:g}"],
              [[n, fmt(r.get("time")), fmt(r["rows"]), fmt(r["terms"]), fmt(r["predicted"]), fmt(r["chi2"])]
               for n, r in pf["by_n"].items()])


# ------------------------------------------------------------ 2: merge
def merge():
    data = rows("merge")
    check = rows("merge_check")
    same = len(data) == len(check) and all(a["p"] == b["p"] for a, b in zip(data, check))
    MD.append("## 2. Merging in the r x c method\n")
    MD.append(f"{len(data)} tables; the counted copy gives the same p-values as the core: {'yes' if same else 'NO'}. "
              f"Stopped (bounds only): {sum(not r['exact'] for r in data)}.\n")
    OUT["merge_same"] = same
    g = defaultdict(list)
    for r in data:
        if not r["exact"]:
            continue
        s = r["steps"]
        P, E, T = (sum(x[q] for x in s) for q in ("pairs", "entries", "tables"))
        big = max(s, key=lambda x: x["pairs"])  # the step with the most pairs
        g[(r["r"], r["c"], r["margins"], r["stat"], r["N"], r["level"])].append(
            dict(p=r["p"], pairs=P, entries=E, tables=T, merge=P / E, per=T / E, states=big["states"],
                 per_state=big["entries"] / max(1, big["states"]), big=big["pairs"] / max(1, big["entries"])))
    body, S = [], {}
    for key, v in sorted(g.items()):
        m = {q: st.median(x[q] for x in v) for q in v[0]}
        S["|".join(map(str, key))] = m
        body.append([f"{key[0]} x {key[1]}", key[2], key[3], key[4], key[5], fmt(m["p"], 4), fmt(m["pairs"], 0), fmt(m["entries"], 0),
                     fmt(m["merge"]), fmt(m["per"]), fmt(m["per_state"], 1)])
    OUT["merge"] = S
    MD.append("Main table: pairs before the merge / entries after it (in brackets: partial tables per entry); all the steps "
              "together; median of three draws of the margins.\n")
    main_rows, big = [], {}
    for shape in ((2, 6), (3, 4), (4, 4), (3, 6)):
        for stat in ("chisq", "prob"):
            for level in (0.5, 1e-3):
                line = [f"{shape[0]} x {shape[1]}", stat, level]
                N = min(max(k[4] for k in g if k[:4] == (*shape, mg, stat)) for mg in ("unequal", "rows", "equal"))
                line.append(N)
                for mg in ("unequal", "rows", "equal"):
                    m = S["|".join(map(str, (*shape, mg, stat, N, level)))]
                    big["|".join(map(str, (*shape, mg, stat, level)))] = dict(N=N, **m)
                    line.append(f"{fmt(m['merge'])} [{fmt(m['per'])}]")
                main_rows.append(line)
    OUT["merge_big"] = big
    table(["table", "statistic", "p near", "N", "unequal margins", "equal rows only", "equal rows and equal columns"], main_rows)
    MD.append("Growth with N, equal rows and equal columns, X^2:\n")
    body, gr = [], defaultdict(list)
    for r in rows("growth"):
        P, E, T = (sum(x[q] for x in r["steps"]) for q in ("pairs", "entries", "tables"))
        gr[(r["r"], r["c"], r["level"])].append(dict(N=r["N"], pairs=P, entries=E, tables=T, merge=P / E, per=T / E))
    for key, v in sorted(gr.items()):
        ex = [slope([(d["N"], d[q]) for d in v if d["N"] >= 96]) for q in ("entries", "tables")]
        body.append([f"{key[0]} x {key[1]}", key[2], "; ".join(f"{d['N']}: {fmt(d['merge'])} [{fmt(d['per'], 1)}]" for d in v),
                     fmt(ex[0]), fmt(ex[1])])
    table(["table", "p near", "N: pairs / entries [partial tables / entry]", "exponent of N, entries", "exponent of N, partial tables"], body)
    OUT["growth"] = {"|".join(map(str, k)): v for k, v in gr.items()}
    MD.append("All the sizes (median of the three draws of the margins):\n")
    table(["table", "margins", "statistic", "N", "p near", "p", "pairs", "entries", "pairs / entries", "partial tables / entry",
           "entries per state, largest step"], body)
    # per step, one case
    MD.append("Per step, first draw, p near 1e-3, N = 192:\n")
    body = []
    for r in data:
        if r["N"] == 192 and r["draw"] == 0 and r["level"] == 1e-3 and r["margins"] != "rows":
            for s in r["steps"]:
                if s["pairs"]:
                    body.append([f"{r['r']} x {r['c']}", r["margins"], r["stat"], f"{s['dir']} {s['columns']}", s["states"], s["pairs"],
                                 s["entries"], fmt(s["pairs"] / s["entries"]), fmt(s["tables"] / s["entries"])])
    table(["table", "margins", "statistic", "step (columns)", "states", "pairs", "entries", "pairs / entries", "partial tables / entry"], body)


# ------------------------------------------------------------ 3: rank test
def ranks():
    MD.append("## 3. Mann-Whitney test\n")
    ser = defaultdict(list)
    for r in rows("ranks_dp"):
        ser[(r["k"], r["levels"], r["f1"], r["drop"])].append(r)
    MD.append("### Dynamic programming: with the drop of the negligible states against no drop\n")
    body, gain = [], []
    for key, v in sorted(ser.items()):
        if key[3]:
            full = {d["N"]: d for d in ser[(*key[:3], False)]}
            for d in v:
                f = full.get(d["N"])
                if f:
                    gain.append(dict(N=d["N"], kept=d["states"] / f["states"], gain=f["work"] / d["work"]))
                    assert abs(d["p"] - f["p"]) <= 1e-12 * f["p"], (key, d["N"])
                body.append([*key[:3], d["N"], fmt(d["states"]), f"{d['states'] / f['states']:.0%}" if f else "-", fmt(d["work"]),
                             fmt(f["work"] / d["work"]) if f else "-", fmt(d["t"])])
    table(["k", "levels", "n1 / N", "N", "states", "kept by the drop", "multiply-adds", "gain of the drop", "time (s)"], body)
    MD.append("### Fitted exponents of N\n")
    body, EX = [], {}
    for key, v in sorted(ser.items()):
        for lo, hi in ((50, 200), (200, 1000), (1000, 4000)):
            w = [d for d in v if lo <= d["N"] <= hi]
            e = {q: slope([(d["N"], d[q]) for d in w]) for q in ("work", "states", "t")}
            if e["work"] is None:
                continue
            EX["|".join(map(str, (*key, lo)))] = e
            body.append([*key[:3], "yes" if key[3] else "no", f"{lo}-{w[-1]['N']}", fmt(e["work"]), fmt(e["states"]), fmt(e["t"])])
    table(["k", "levels", "n1 / N", "drop", "N", "multiply-adds", "states", "time"], body)
    MD.append("### Choice of the method: listing for at most K levels, dynamic programming above\n")
    data = rows("ranks_choice")
    for d in data:
        if "t_list" in d:
            assert abs(d["p"] - d["p_list"]) <= 1e-11 * d["p"] + 1e-24, d
    body, CH = [], []
    for K in range(2, 10):
        ok = [d for d in data if d["k"] > K or "t_list" in d]
        t = [d["t_list"] if d["k"] <= K else d["t_dp"] for d in ok]
        b = [min(d["t_dp"], d.get("t_list", math.inf)) for d in ok]
        q = [x / y for x, y in zip(t, b)]
        w = max(range(len(q)), key=q.__getitem__)
        CH.append(dict(K=K, tables=len(ok), missing=len(data) - len(ok), mean=math.exp(sum(map(math.log, q)) / len(q)), worst=q[w],
                       worst_k=ok[w]["k"], worst_N=ok[w]["N"], worst_t=t[w]))
        body.append([K, len(ok), fmt(CH[-1]["mean"]), fmt(q[w], 1), f"k = {ok[w]['k']}, N = {ok[w]['N']}, {t[w]:.2g} s", fmt(sum(t))])
    table(["K", "tables", "time / time of the better method (geometric mean)", "worst ratio", "worst case", "total time (s)"], body)
    OUT["ranks"] = dict(exponents=EX, gain=gain, choice=CH, sizes=[min(d["N"] for d in data), max(d["N"] for d in data)],
                        published=sum(d["tag"] == "published" for d in data))


if __name__ == "__main__":
    tails()
    merge()
    ranks()
    (RES / "summary.json").write_text(json.dumps(OUT, indent=1))
    (RES / "summary.md").write_text("\n".join(MD))
