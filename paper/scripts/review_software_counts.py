#!/usr/bin/env python3
"""Number of open-access full texts of Europe PMC (2006-2026) that name some functions of SciPy and R.

Query: "<name>" AND OPEN_ACCESS:y AND HAS_FT:y AND PUB_YEAR:[2006 TO 2026] (Europe PMC REST search; the hit count
only). Writes paper/generated/software_counts.json with the date of the search. About ten requests.
Run: python3 paper/scripts/review_software_counts.py
"""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "generated" / "software_counts.json"
NAMES = ["kstest", "ks_2samp", "cramervonmises", "barnard_exact", "boschloo_exact", "mannwhitneyu", "ks.test"]


def hits(name):
    q = f'"{name}" AND OPEN_ACCESS:y AND HAS_FT:y AND PUB_YEAR:[2006 TO 2026]'
    u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        dict(query=q, format="json", pageSize=1, resultType="idlist"))
    for i in range(5):
        try:
            req = urllib.request.Request(u, headers={"User-Agent": "research-client"})
            return int(json.load(urllib.request.urlopen(req, timeout=60))["hitCount"])
        except Exception:
            time.sleep(3 * (i + 1))
    return None


def main():
    res = {n: hits(n) for n in NAMES}
    json.dump({"date": time.strftime("%Y-%m-%d"), "query": '"<name>" AND OPEN_ACCESS:y AND HAS_FT:y AND PUB_YEAR:[2006 TO 2026]',
               "hits": res}, open(OUT, "w"), indent=1)
    print(res)


if __name__ == "__main__":
    main()
