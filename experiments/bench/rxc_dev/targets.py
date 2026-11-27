"""Bounds of the published rows that stop, at a given time limit.
usage: python3 targets.py LIMIT [jobs]"""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
IDS = ("random_pmc-232-3 random_pmc-301-2 random_pmc-326-1 random_pmc-326-4 random_pmc-326-6 random_pmc-33-2 "
       "random_pmc-33-3 medicine_h-akhtar-gov econ_h-cruz-1 psych_h-higgins16_aud ext_smallp-hh_ferritin "
       "med-Immun_occupation infeasible-08 random_pmc-395-3").split()
rows = {r["id"]: r for r in json.load(open(os.path.join(HERE, "../../../data/published_tests/published_tests.json")))["rows"]}
lim = sys.argv[1]
def one(i):
    r = rows[i]; t = r["counts"]
    inp = f"{len(t)} {len(t[0])}\n" + "\n".join(" ".join(map(str, x)) for x in t) + "\n"
    # one call (no repeats: the call takes the full time)
    o = subprocess.run([os.path.join(HERE, "bench_rxc"), "pub", r["exact_stat_used"], lim, "1"], input=inp,
                       capture_output=True, text=True, timeout=float(lim) + 10).stdout.split()
    return i, r, o
with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as ex:
    for i, r, o in ex.map(one, IDS):
        if o[0] == "BOUND":
            lo, hi, t = float(o[4]), float(o[1]), float(o[2])
        else:
            lo = hi = float(o[1]); t = float(o[2])
        dec = "p<0.05" if hi < 0.05 else ("p>=0.05" if lo >= 0.05 else "open")
        dec3 = "p<0.001" if hi < 0.001 else ("p>=0.001" if lo >= 0.001 else "open")
        print(f"{i:24s} {r['exact_stat_used']:5s} approx={r['approx_p']:.2g} [{lo:.3g}, {hi:.3g}] t={t:.1f} {o[0]} 0.05:{dec} 0.001:{dec3}", flush=True)
