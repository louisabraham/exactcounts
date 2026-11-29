"""Recompute each Monte Carlo p-value of a contingency table (2 x k or r x c) the way the paper did it.

For tests whose paper used Monte Carlo (method_reported == 'monte_carlo'), this
draws B random tables with the observed margins (the number of tables given in
the paper, else the default of the software named: SPSS 10,000) and also with
SciPy's default (fisher_exact for tables larger than 2 x 2: 9,999 tables).
Statistic: the one used for exact_p (exact_stat_used: prob or chisq).
Output: paper_method.csv (id, B_paper, mc_paper_p, mc_paper_se, mc_scipy_p).
"""
import csv, json, re, sys, time
from pathlib import Path
import numpy as np
from scipy.special import gammaln
from scipy.stats import random_table

HERE = Path(__file__).resolve().parents[1]
rows = [r for r in csv.DictReader(open(HERE / "published_tests.csv")) if r.get("counts_public") != "false"]


def mc(table, B, seed, stat="prob"):
    t = np.asarray(table)
    rs, cs = t.sum(1), t.sum(0)
    e = np.outer(rs, cs) / t.sum()

    def T(x):  # larger = more extreme
        if stat == "chisq":
            return ((x - e) ** 2 / e).sum(axis=(-2, -1))
        return gammaln(x + 1).sum(axis=(-2, -1))
    obs = T(t)
    rng = np.random.default_rng(seed)
    hits, done = 0, 0
    while done < B:
        m = min(20000, B - done)
        s = random_table(rs, cs, seed=rng).rvs(m)
        hits += int((T(s) >= obs - 1e-7 * max(abs(obs), 1)).sum())
        done += m
    return hits / B  # SciPy and R use (hits + 1) / (B + 1); see below


def b_paper(r):
    s = (r["test_reported"] + " " + r["notes"] + " " + r["software_reported"] + " " + r.get("method_quote", "")).lower()
    m = re.search(r"(\d[\d,]*)\s*(k\b|000\b|,000)", s)
    if "100k" in s or "100,000" in s or "100 000" in s:
        return 100000
    if "10k" in s or "10,000" in s or "10 000" in s or "spss" in s:
        return 10000
    return None


out, seen = [], set()
for r in rows:
    if r["method_reported"] != "monte_carlo" or r["test_family"] not in ("contingency_2xk", "contingency_rxc"):
        continue
    if not r["exact_p"] or r["id"] in seen:
        continue
    seen.add(r["id"])
    table = json.loads(r["counts"])
    B = b_paper(r)
    t0 = time.time()
    st = r["exact_stat_used"] or "prob"
    pp = mc(table, B or 2000, 1, st)
    ps = mc(table, 9999, 2, st)
    out.append(dict(id=r["id"], stat=st, B_paper=B or "", B_used=B or 2000,
                    mc_paper_p=(pp * (B or 2000) + 1) / ((B or 2000) + 1),
                    mc_paper_se=(pp * (1 - pp) / (B or 2000)) ** 0.5,
                    mc_scipy_p=(ps * 9999 + 1) / 10000,
                    exact_p=r["exact_p"], reported_p=r["reported_p"],
                    sec=round(time.time() - t0, 2)))
    print(out[-1], file=sys.stderr)
with open(HERE / "paper_method.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader(); w.writerows(out)
