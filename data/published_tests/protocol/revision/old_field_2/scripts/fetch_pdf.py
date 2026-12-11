"""For DOIs without a JATS file: get a PDF (MDPI via mdpi-res.com, else OpenAlex pdf_url), save it in
../src/<audit>/<safe doi>.pdf and convert it with pdftotext -layout to <safe doi>.txt.
Usage: python3 fetch_pdf.py [doi ...]  (default: every DOI of dois.tsv without a .xml or .txt)"""
import json, os, re, subprocess, sys, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "src")
UA = {"User-Agent": "research-client"}
MDPI = {"jrfm": "jrfm", "economies": "economies", "g": "games", "ijfs": "ijfs", "ijerph": "ijerph",
        "plants": "plants", "ani": "animals", "vetsci": "vetsci"}


def get(url, timeout=60):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read(), r.headers.get("Content-Type", "")


def safe(doi):
    return doi.replace("/", "_").replace(":", "_")


def mdpi_url(doi):
    m = re.match(r"10\.3390/([a-z]+?)(\d+)$", doi)
    if not m:
        return None
    code, num = m.groups()
    j = MDPI.get(code)
    if not j:
        return None
    # number = volume (1-2 digits) + issue (2 digits) + article (rest)
    for vlen in (2, 1):
        vol, rest = num[:vlen], num[vlen:]
        if len(rest) < 3:
            continue
        art = rest[2:]
        name = "%s-%02d-%05d" % (j, int(vol), int(art))
        yield "https://mdpi-res.com/d_attachment/%s/%s/article_deploy/%s.pdf" % (j, name, name)


rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "dois.tsv"))]
want = set(sys.argv[1:])
for audit, doi in rows:
    if want and doi not in want:
        continue
    base = os.path.join(SRC, audit, safe(doi))
    if not want and (os.path.exists(base + ".xml") or os.path.exists(base + ".txt")):
        continue
    os.makedirs(os.path.dirname(base), exist_ok=True)
    urls = list(mdpi_url(doi) or [])
    try:
        d = json.loads(get("https://api.openalex.org/works/doi:" + doi)[0])
        for loc in [d.get("best_oa_location")] + (d.get("locations") or []):
            if loc and loc.get("pdf_url"):
                urls.append(loc["pdf_url"])
    except Exception as e:
        print("openalex fail", doi, e)
    status = "no pdf"
    for u in urls:
        try:
            b, ct = get(u)
            if b[:5] == b"%PDF-":
                open(base + ".pdf", "wb").write(b)
                subprocess.run(["pdftotext", "-layout", base + ".pdf", base + ".txt"], check=True)
                status = "ok " + u
                break
        except Exception as e:
            status = "fail " + str(e)[:50]
        time.sleep(0.5)
    print(audit, doi, status, flush=True)
