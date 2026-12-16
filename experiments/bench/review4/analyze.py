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
KINDS = ("first", "long", "edge", "error")


def crossing(pts, level=0.5):
    """First n where the share reaches level (log-log interpolation); None if never."""
    for (n0, s0), (n1, s1) in zip(pts, pts[1:]):
        if s0 < level <= s1:
            return math.exp(math.log(n0) + math.log(level / s0) / math.log(s1 / s0) * math.log(n1 / n0))
    return None


def tails():
    time = {(r["family"], r["shape"], r["stat"], r["target"], r["n"]): r for r in rows("tails_time")}
    data = defaultdict(list)
    worst, free = 0.0, defaultdict(float)
    for r in rows("tails_count"):
        u, f = r["update"], r["free"]
        key = (r["family"], r["shape"], r["stat"], r["target"])
        t = time.get(key + (r["n"],), {})
        d = dict(n=r["n"], k=r["k"], p=r["p"], rows=u["rows"], walk=u["rows"] + u["nodes"], steps=u["steps"],
                 sums=sum(u["sums_" + x] for x in KINDS), terms=sum(u["terms_" + x] for x in KINDS),
                 sums_error=u["sums_error"], terms_error=u["terms_error"],
                 free_steps=f["steps"], free_terms=sum(f["terms_" + x] for x in KINDS),
                 direct=r.get("direct", {}).get("direct_terms"), over=r["t_update"] / r["t_free"],
                 t_first=t.get("t_first"), t_setup=t.get("t_setup"), t_update=t.get("t_update"), t_direct=t.get("t_direct"))
        d["share"] = d["terms"] / (d["terms"] + d["steps"])
        data[key].append(d)
        if r["p_direct"] > 0:
            worst = max(worst, abs(r["p"] / r["p_direct"] - 1))
            g = (r["family"], r["k"])
            free[g] = max(free[g], abs(r["p_free"] / r["p_direct"] - 1))
    MD.append("## 1. Tail pass\n")
    MD.append(f"Largest relative difference of p, updates against direct sums: {worst:.1e}. With no limit on the "
              "rounding error: " + ", ".join(f"{g[0]} k={g[1]}: {v:.1e}" for g, v in sorted(free.items())) + ".\n")
    OUT["tails_worst"] = worst
    OUT["tails_free_worst"] = {f"{g[0]}{g[1]}": v for g, v in free.items()}
    agg = {}
    for fam, k in (("mn", 3), ("mn", 4), ("t23", 3)):
        name = f"{fam}{k}" if fam == "mn" else fam
        ser = {key: v for key, v in data.items() if key[0] == fam and v[0]["k"] == k}
        ns = sorted({d["n"] for v in ser.values() for d in v})
        MD.append(f"### {name}: median over the shapes and the levels of p (all n: {len(ser)} series)\n")
        body, A = [], {}
        for n in ns:
            ds = [d for v in ser.values() for d in v if d["n"] == n]

            def med(f):
                x = [f(d) for d in ds if f(d) is not None]
                return st.median(x) if len(x) >= 6 else None  # not a median of a few easy cases
            row = dict(
                cases=len(ds),
                update=med(lambda d: d["t_update"] / d["t_first"] if d["t_first"] else None),
                update_setup=med(lambda d: d["t_update"] / (d["t_first"] + d["t_setup"]) if d["t_first"] else None),
                direct=med(lambda d: d["t_direct"] / d["t_first"] if d["t_first"] and d["t_direct"] else None),
                gain=med(lambda d: d["t_direct"] / d["t_update"] if d["t_direct"] and d["t_update"] else None),
                steps=med(lambda d: d["steps"] / d["walk"]), sums=med(lambda d: d["sums"] / d["walk"]),
                per_sum=med(lambda d: d["terms"] / d["sums"]), between=med(lambda d: d["steps"] / d["sums"]),
                share=med(lambda d: d["share"]), share_lo=min(d["share"] for d in ds), share_hi=max(d["share"] for d in ds),
                over=med(lambda d: d["over"]), over_hi=max(d["over"] for d in ds),
                direct_terms=med(lambda d: d["direct"] / d["walk"] if d["direct"] else None),
                err=med(lambda d: d["terms_error"] / d["terms"]))
            A[n] = row
            body.append([n, row["cases"], fmt(row["update"]), fmt(row["update_setup"]), fmt(row["direct"]), fmt(row["gain"], 1), fmt(row["steps"]),
                         fmt(row["sums"], 3), fmt(row["between"], 0), fmt(row["per_sum"], 0),
                         f"{row['share'] or row['share_lo']:.0%} ({row['share_lo']:.0%}-{row['share_hi']:.0%})", f"{row['err']:.0%}" if row["err"] else "-",
                         fmt(row["over"]), fmt(row["direct_terms"], 0)])
        table(["n", "cases", "update / first", "update / (set-up + first)", "direct / first", "direct / update", "steps per row", "new sums per row",
               "steps per new sum", "terms per new sum", "share of terms from new sums", "of them: error limit",
               "time with / without the error limit", "direct: terms per row"], body)
        # exponents, n >= 1e4
        ex = defaultdict(list)
        cross, half = [], []
        for key, v in sorted(ser.items()):
            w = [d for d in v if d["n"] >= 1e4]
            for q, f in (("t_first", lambda d: d["t_first"]), ("t_update", lambda d: d["t_update"]),
                         ("t_direct", lambda d: d["t_direct"]),
                         ("set-up + first + update (whole call)", lambda d: d["t_setup"] + d["t_first"] + d["t_update"] if d["t_first"] else None),
                         ("set-up + first + direct (whole call)", lambda d: d["t_setup"] + d["t_first"] + d["t_direct"] if d["t_first"] and d["t_direct"] else None),
                         ("walk", lambda d: d["walk"]), ("steps", lambda d: d["steps"]),
                         ("new terms", lambda d: d["terms"]), ("steps + new terms", lambda d: d["steps"] + d["terms"]),
                         ("no error limit: steps + terms", lambda d: d["free_steps"] + d["free_terms"]),
                         ("new sums", lambda d: d["sums"]), ("direct terms", lambda d: d["direct"])):
                s = slope([(d["n"], f(d)) for d in w if f(d)])
                if s is not None:
                    ex[q].append(s)
            # n where half of the terms come from new sums (n >= 1e4: the first sums count for small n)
            w = [(d["n"], d["share"]) for d in v if d["n"] >= 1e4]
            cross.append((key, w[0][1], crossing(w), w[-1]))
            # n where the new sums take half of the time of the tail pass
            half.append(crossing([(d["n"], d["over"]) for d in v if d["n"] >= 1e4], 2.0))
        table(["fitted exponent of n (n >= 1e4)", "median", "lowest", "highest"],
              [[q, f"{st.median(v):.2f}", f"{min(v):.2f}", f"{max(v):.2f}"] for q, v in ex.items()])
        bytarget = {}
        for tg in (1e-4, 1e-10, 1e-20):
            bytarget[str(tg)] = {str(n): st.median([d["share"] for key, v in ser.items() if key[3] == tg for d in v if d["n"] == n])
                                 for n in ns if any(d["n"] == n for key, v in ser.items() if key[3] == tg for d in v)}
        table(["share of terms from new sums, by p"] + [str(n) for n in ns],
              [[tg] + [f"{b[str(n)]:.0%}" if str(n) in b else "-" for n in ns] for tg, b in bytarget.items()])
        reached = sorted(h for h in half if h)
        MD.append(f"n where the new sums of the error limit double the time (n >= 1e4): reached in {len(reached)} of {len(half)} series"
                  + (f", median {st.median(reached):.1e}, from {reached[0]:.1e} to {reached[-1]:.1e}" if reached else "") + ".\n")
        agg[name] = dict(double_time=half,by_n={str(n): r for n, r in A.items()}, share_by_p=bytarget,
                         exponents={q: dict(median=st.median(v), lo=min(v), hi=max(v)) for q, v in ex.items()},
                         cross=[dict(shape=c[0][1], stat=c[0][2], target=c[0][3], share_1e4=c[1], n_half=c[2], last=c[3])
                                for c in cross])
        table(["shape", "statistic", "p", "share at n = 1e4", "n where the share reaches 50 %", "largest n", "share there"],
              [[c[0][1], c[0][2], c[0][3], f"{c[1]:.0%}", "below 1e4" if c[1] >= 0.5 else (f"{c[2]:.1e}" if c[2] else "not reached"),
                c[3][0], f"{c[3][1]:.0%}"] for c in cross])
    OUT["tails"] = agg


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
    cnt, tim = rows("ranks_count"), {}
    for r in rows("ranks_time"):
        tim[(r["k"], r["levels"], r["f1"], r["N"], r["drop"])] = r
    MD.append("## 3. Mann-Whitney test with many levels\n")
    ser = defaultdict(list)
    for r in cnt:
        K = len(r["work_fwd"])
        F, B = r["work_fwd"], r["work_bwd"]
        one = min(sum(F), sum(B))
        two = [sum(F[:a]) + sum(B[:K - a]) for a in range(1, K)]
        a = r["split"]
        t = tim.get((r["k"], r["levels"], r["f1"], r["N"], r["drop"]), {})
        ser[(r["k"], r["levels"], r["f1"], r["drop"])].append(dict(
            N=r["N"], one=one, two=two[a - 1], best=min(two), best_at=two.index(min(two)) + 1, split=a, K=K,
            states=sum(r["stored_fwd"][:a]) + sum(r["stored_bwd"][:K - a]),
            reach=sum(r["reach_fwd"][:a]) + sum(r["reach_bwd"][:K - a]),
            t_one=t.get("t_one"), t_two=t.get("t_two"), est=r["est"]))
    S = {}
    MD.append("### Two passes joined (level of the core) against one pass over all the levels, with the drop\n")
    body = []
    for key, v in sorted(ser.items()):
        S["|".join(map(str, key))] = v
        if key[3]:
            for d in v:
                body.append([key[0], key[1], key[2], d["N"], f"{d['split']} of {d['K']}", fmt(d["one"]), fmt(d["two"]), fmt(d["one"] / d["two"]),
                             fmt(d["two"] / d["best"], 3), fmt(d["t_one"]), fmt(d["t_two"]), fmt(d["t_one"] / d["t_two"]) if d["t_two"] else "-"])
    table(["k", "levels", "n1 / N", "N", "join after level", "work, one pass", "work, two passes", "gain (work)",
           "work / work of the best level", "time one pass (s)", "time two passes (s)", "gain (time)"], body)
    MD.append("### With the drop against no drop (two passes, the same join)\n")
    MD.append("The method stores, for each j, one cell for every integer s between the smallest and the largest kept value. With "
              "equal level totals, most of these cells are not reachable (the scores have a common divisor).\n")
    body = []
    for key, v in sorted(ser.items()):
        if not key[3]:
            full = {d["N"]: d for d in v}
            for d in ser[(*key[:3], True)]:
                if d["N"] in full:
                    f = full[d["N"]]
                    body.append([key[0], key[1], key[2], d["N"], fmt(f["states"]), fmt(d["states"]), f"{d['states'] / f['states']:.0%}",
                                 fmt(f["reach"]), fmt(d["reach"]), f"{d['reach'] / f['reach']:.0%}",
                                 fmt(f["two"]), fmt(d["two"]), fmt(f["two"] / d["two"])])
    table(["k", "levels", "n1 / N", "N", "cells stored, no drop", "cells stored, drop", "kept",
           "reachable states, no drop", "with the drop", "kept", "work, no drop", "work, drop", "gain (work)"], body)
    MD.append("### Fitted exponents of N\n")
    body, EX = [], {}
    for key, v in sorted(ser.items()):
        for lo, hi in ((50, 200), (200, 1000), (1000, 4000)):
            w = [d for d in v if lo <= d["N"] <= hi]
            e = {q: slope([(d["N"], d[q]) for d in w]) for q in ("two", "one", "states", "reach", "t_one", "t_two")}
            if e["two"] is None:
                continue
            EX["|".join(map(str, (*key, lo)))] = e
            body.append([key[0], key[1], key[2], "yes" if key[3] else "no", f"{lo}-{w[-1]['N']}", fmt(e["two"]), fmt(e["one"]), fmt(e["states"]), fmt(e["t_one"]), fmt(e["t_two"])])
    table(["k", "levels", "n1 / N", "drop", "N", "work, two passes", "work, one pass", "cells stored", "time, one pass", "time, two passes"], body)
    OUT["ranks"], OUT["ranks_exp"] = S, EX
    MD.append("### Check of the constants of the cost model (one thread)\n")
    body, mod = [], rows("ranks_model")
    for r in mod:
        body.append([r["k"], r["N"], fmt(r["dp_cost"]), fmt(1e9 * r["t_dp"] / r["dp_cost"], 3), fmt(r["est_steps"]),
                     ("" if r["complete"] else "> ") + fmt(r["steps"]), fmt(r["est_steps"] / r["steps"], 1) if r["complete"] else "-",
                     fmt(1e9 * r["t_list"] / r["steps"], 1), "yes" if r["tried"] else "no", fmt(r["budget"]),
                     "-" if not r["tried"] else "yes" if r["complete"] and r["steps"] <= r["budget"] else "no (stopped)"])
    table(["k", "N", "dp_cost (units)", "DP: ns per unit", "estimated steps", "steps", "estimate / steps", "listing: ns per step",
           "listing tried", "budget (steps)", "listing finishes"], body)
    OUT["model"] = mod


if __name__ == "__main__":
    tails()
    merge()
    ranks()
    (RES / "summary.json").write_text(json.dumps(OUT, indent=1))
    (RES / "summary.md").write_text("\n".join(MD))
