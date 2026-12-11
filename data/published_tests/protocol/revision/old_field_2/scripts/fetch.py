"""Fetch JATS full texts for the DOIs of dois.tsv into ../src/<audit>/.
DOI -> PMCID with NCBI idconv; full text with NCBI efetch db=pmc (fallback Europe PMC fullTextXML).
Writes ../src/index.tsv: audit, doi, pmcid, file, status."""
import csv, json, os, sys, time, urllib.request, urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "src")
UA = {"User-Agent": "research-client"}


def get(url, timeout=60):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def safe(doi):
    return doi.replace("/", "_").replace(":", "_")


rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "dois.tsv"))]
if len(sys.argv) > 1:
    rows = [r for r in rows if r[0] == sys.argv[1]]
dois = [d for _, d in rows]
pmc = {}
for i in range(0, len(dois), 50):
    q = urllib.parse.urlencode(dict(ids=",".join(dois[i:i + 50]), format="json", tool="research-client", email="none@example.org"))
    d = json.loads(get("https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?" + q))
    for rec in d.get("records", []):
        if rec.get("pmcid"):
            pmc[rec["doi"].lower()] = rec["pmcid"]
    time.sleep(0.5)

idx = []
for audit, doi in rows:
    os.makedirs(os.path.join(SRC, audit), exist_ok=True)
    p = pmc.get(doi.lower(), "")
    fn = os.path.join(SRC, audit, safe(doi) + ".xml")
    status = "no_pmcid"
    if p:
        if os.path.exists(fn) and os.path.getsize(fn) > 5000:
            status = "ok"
        else:
            for url in ["https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=" + p[3:],
                        "https://www.ebi.ac.uk/europepmc/webservices/rest/%s/fullTextXML" % p]:
                try:
                    b = get(url)
                    if b"<body" in b or b"<table" in b:
                        open(fn, "wb").write(b)
                        status = "ok"
                        break
                    status = "no_body"
                except Exception as e:
                    status = "error " + str(e)[:60]
                time.sleep(0.5)
    idx.append((audit, doi, p, os.path.relpath(fn, SRC) if status == "ok" else "", status))
    print(audit, doi, p, status, flush=True)
with open(os.path.join(SRC, "index_%s.tsv" % (sys.argv[1] if len(sys.argv) > 1 else "all")), "w") as f:
    for r in idx:
        f.write("\t".join(r) + "\n")
