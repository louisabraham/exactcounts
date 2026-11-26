"""Summary of a published_bench.py run: rows where the existing tool is faster,
rows that stop, and the accuracy against the stored exact p-values.

usage: python3 published_summary.py RUN.jsonl [--all]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "..", "data", "published_tests", "published_tests.json")


def main():
    rows = [json.loads(l) for l in open(sys.argv[1])]
    show_all = "--all" in sys.argv
    ok_ex = [d for d in rows if (d["existing_status"] or "").startswith("ok")]
    slower = [d for d in ok_ex if d["status"] != "OK" or d["t"] > d["t_existing"]]
    print(f"{len(rows)} rows; existing tool ok on {len(ok_ex)}; ours slower or not exact on {len(slower)}")
    slower.sort(key=lambda d: -(d.get("t", 99) / d["t_existing"]))
    for d in slower if show_all else slower[:40]:
        print(f"  {d['id']:34s} {d['shape']:5s} n={d['n']:<8} {d['stat']:5s} {d['status']:6s} "
              f"ours {d.get('t', -1):.3g} s  existing {d['t_existing']:.3g} s  ratio {d.get('t', 99) / d['t_existing']:.2f}"
              f"  p={d.get('p', -1):.3g}")
    stop = [d for d in rows if d["status"] != "OK"]
    print(f"rows without an exact p: {len(stop)}")
    for d in stop:
        print(f"  {d['id']:34s} {d['shape']:5s} n={d['n']:<8} {d['stat']:5s} {d['status'][:40]:40s} "
              f"p_upper={d.get('p', float('nan')):.3g} t={d.get('t', float('nan')):.3g}")
    worst, wid, nboth = 0.0, None, 0
    for d in rows:
        if d["status"] == "OK" and d["exact_status"] == "ok" and d["exact_p"] is not None:
            nboth += 1
            rel = abs(d["p"] - d["exact_p"]) / max(d["exact_p"], 1e-300)
            if rel > worst:
                worst, wid = rel, (d["id"], d["p"], d["exact_p"])
    print(f"accuracy: {nboth} rows exact in both runs; max relative difference to stored exact_p {worst:.3g} at {wid}")
    # against the p-value of the existing tool (R fisher.test, same ordering "prob" only)
    ds = {r["id"]: r for r in json.load(open(DATA))["rows"]}
    worst, wid, nb = 0.0, None, 0
    for d in rows:
        r = ds[d["id"]]
        ep = r.get("existing_exact_p")
        if d["status"] != "OK" or d["stat"] != "prob" or ep is None or not (r.get("existing_exact_status") or "").startswith("ok"):
            continue
        nb += 1
        rel = abs(d["p"] - ep) / max(ep, 1e-300)
        if rel > worst:
            worst, wid = rel, (d["id"], d["n"], d["p"], ep)
    print(f"accuracy: {nb} 'prob' rows with a fisher.test p; max relative difference {worst:.3g} at {wid}")
    tot = sum(d.get("t", 60) for d in rows)
    print(f"total time of ours {tot:.1f} s")


if __name__ == "__main__":
    main()
