"""Draw a simple random sample of open-access papers that name a test on counts.

Frame: Europe PMC records with OPEN_ACCESS:y, HAS_FT:y, PUB_YEAR 2006-2025 whose
full text contains one of TERMS (the query is in FRAME). Method: draw PMCID
numbers uniformly at random (with a fixed seed) in [LO, HI], ask Europe PMC
which of them are in the frame (150 numbers per query), and keep the hits in
the order of the draw. Each paper of the frame with a PMCID in [LO, HI] has the
same chance to be drawn, so the first m papers of sample.csv are a simple
random sample of the frame. Writes sample.csv and draws.json (every query,
for the estimate of the frame size).

usage: python3 draw_sample.py [--target 400] [--seed 20261126]
"""
import argparse
import csv
import json
import random
import time
import urllib.parse
import urllib.request

TERMS = ('("chi-square" OR "chi-squared" OR "chi square" OR "Fisher\'s exact" OR "Fisher exact" OR '
         '"Mann-Whitney" OR "rank-sum" OR "Kolmogorov-Smirnov" OR "goodness of fit" OR "goodness-of-fit")')
FRAME = f"{TERMS} AND OPEN_ACCESS:y AND HAS_FT:y AND PUB_YEAR:[2006 TO 2025]"
LO, HI, BATCH = 1_000_000, 12_600_000, 150


def query(q, size):
    u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        dict(query=q, format="json", pageSize=size, resultType="lite"))
    for i in range(6):
        try:
            req = urllib.request.Request(u, headers={"User-Agent": "research-client"})
            return json.load(urllib.request.urlopen(req, timeout=60))
        except Exception:
            time.sleep(3 * (i + 1))
    raise RuntimeError("Europe PMC does not answer")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", type=int, default=400)
    ap.add_argument("--seed", type=int, default=20261126)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    seen, rows, draws = set(), [], []
    while len(rows) < a.target:
        ids = []
        while len(ids) < BATCH:
            i = rng.randint(LO, HI)
            if i not in seen:
                seen.add(i)
                ids.append(i)
        q = "(" + " OR ".join(f"PMCID:PMC{i}" for i in ids) + f") AND {FRAME}"
        d = query(q, BATCH)
        hits = {r["pmcid"]: r for r in d["resultList"]["result"] if r.get("pmcid")}
        draws.append(dict(n_drawn=len(ids), n_hits=len(hits)))
        for i in ids:  # keep the order of the draw
            r = hits.get(f"PMC{i}")
            if r and len(rows) < a.target:
                rows.append(dict(rank=len(rows) + 1, pmcid=r["pmcid"], doi=(r.get("doi") or "").lower(),
                                 year=r.get("pubYear"), journal=r.get("journalTitle"), title=r.get("title")))
        print(len(rows), flush=True)
    with open("sample.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    json.dump(dict(frame=FRAME, lo=LO, hi=HI, seed=a.seed, draws=draws), open("draws.json", "w"), indent=1)


if __name__ == "__main__":
    main()
