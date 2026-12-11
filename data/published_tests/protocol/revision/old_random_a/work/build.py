# Builds new_rows.csv and quotes.csv from the per-paper files rNN.py in this folder.
# Each rNN.py defines NEW (list of dicts) and Q (dict id -> (quote, location[, method_new, test_new, note])).
import csv, json, glob, os, runpy, re
from xml.etree import ElementTree as ET
_T = {}
def text(pmc):
    if pmc not in _T:
        t = ET.parse(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src', pmc + '.xml')).getroot()
        _T[pmc] = " ".join("".join(t.itertext()).split())
    return _T[pmc]
def sent(pmc, pat):
    # the sentence of the full text that contains the regex pat (verbatim)
    s = text(pmc); m = re.search(pat, s)
    if not m: raise SystemExit('NOT FOUND %s %s' % (pmc, pat))
    a = 0
    for mm in re.finditer(r'[.?!](?:[0-9,\u2013-]*\s+|(?=[A-Z]))', s[max(0, m.start() - 3000):m.start()]):
        a = max(0, m.start() - 3000) + mm.end()
    mb = re.search(r'[.?!](?:\s|(?=[A-Z])|$)', s[m.end():])
    b = len(s) if mb is None else m.end() + mb.start() + 1
    q = s[a:b]
    if len(q) > 400: q = q[:397].rsplit(' ', 1)[0] + ' ...'
    return q
def grab(pmc, pat):
    s = text(pmc); m = re.search(pat, s)
    if not m: raise SystemExit('NOT FOUND %s %s' % (pmc, pat))
    return m.group(0)
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.dirname(H)
BASE = os.path.join(OUT, '../../../inputs/random_pmc.csv')
old = list(csv.DictReader(open(BASE)))
hdr = list(old[0].keys())
byrank = {}
for x in old:
    r = x['id'].split('-')[1]
    byrank.setdefault(r, []).append(x)
new_rows, quotes = [], []
for f in sorted(glob.glob(os.path.join(H, 'r*.py')), key=lambda s: int(os.path.basename(s)[1:-3])):
    rank = os.path.basename(f)[1:-3]
    d = runpy.run_path(f, init_globals={'sent': sent, 'grab': grab})
    olds = byrank.get(rank, [])
    nxt = max([int(x['id'].split('-')[2]) for x in olds] + [0]) + 1
    for row in d.get('NEW', []):
        base = olds[0]
        o = {k: '' for k in hdr}
        for k in ('audit', 'field', 'doi', 'citation', 'journal', 'year', 'software_reported'):
            o[k] = base[k]
        o.update(in_paper='true', counts_public='true', alternative='two-sided', alpha='0.05')
        for k, v in row.items():
            if k in ('quote', 'qloc'): continue
            if k == 'counts' and not isinstance(v, str): v = json.dumps(v)
            if k == 'null_probs' and not isinstance(v, str): v = json.dumps(v)
            o[k] = v
        if o['counts_public'] == 'false': o['in_paper'] = 'true'
        o['id'] = 'random_pmc-%s-%d' % (rank, nxt); nxt += 1
        o['method_quote'] = row['quote']; o['method_quote_location'] = row['qloc']
        new_rows.append(o)
    Q = d.get('Q', {})
    ids = [x['id'] for x in olds]
    for i in ids:
        if i not in Q: print('MISSING QUOTE', i)
    for i, v in Q.items():
        if i not in ids: print('UNKNOWN ID', i)
        v = list(v) + [''] * (5 - len(v))
        quotes.append(dict(id=i, method_quote=v[0], method_quote_location=v[1], method_reported_new=v[2], test_reported_new=v[3], note=v[4]))
with open(os.path.join(OUT, 'new_rows.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, hdr + ['method_quote', 'method_quote_location']); w.writeheader(); w.writerows(new_rows)
with open(os.path.join(OUT, 'quotes.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, ['id', 'method_quote', 'method_quote_location', 'method_reported_new', 'test_reported_new', 'note']); w.writeheader(); w.writerows(quotes)
print(len(new_rows), 'new rows;', len(quotes), 'quotes')
