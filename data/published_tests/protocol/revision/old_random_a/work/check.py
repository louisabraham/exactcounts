# Checks: quotes verbatim in the full text; counts and reported_p tokens in the full text; JSON; ids.
import csv, json, re, os, glob, sys
from xml.etree import ElementTree as ET
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.dirname(H)
papers = {x['rank']: x for x in csv.DictReader(open(os.path.join(OUT, '../../random_pmc/papers.csv')))}
def full(rank):
    t = ET.parse(os.path.join(OUT, 'src', papers[rank]['pmcid'] + '.xml')).getroot()
    return " ".join(t.itertext())
def nows(s): return re.sub(r'\s+', '', s)
bad = 0
rows = list(csv.DictReader(open(os.path.join(OUT, 'new_rows.csv'))))
qs = list(csv.DictReader(open(os.path.join(OUT, 'quotes.csv'))))
for x in rows + qs:
    rank = x['id'].split('-')[1]; ft = nows(full(rank))
    q = x['method_quote']
    if q == 'none': continue
    for part in q.split('|'):
        for piece in part.split('...'):
            piece = piece.strip()
            if piece and nows(piece) not in ft:
                print('QUOTE FAIL', x['id'], piece[:120]); bad += 1
fails = {}
for x in rows:
    rank = x['id'].split('-')[1]; ft = full(rank)
    toks = set(re.findall(r'\d+(?:[.,]\d+)?', ft))
    kind = 'rebuilt' if 'rebuilt' in x['data_source'] else ('derived' if 'derived' in x['data_source'] else 'exact')
    if x['counts']:
        c = json.loads(x['counts'])
        flat = c if not isinstance(c[0], list) else [v for r in c for v in r]
        miss = [v for v in flat if str(v) not in toks]
        if miss: fails.setdefault(kind, []).append((x['id'], 'counts', miss))
    p = x['reported_p'].split('(')[0].strip()
    if re.search(r'\d', p) and nows(p) not in nows(ft):
        fails.setdefault('p', []).append((x['id'], 'p', p))
for k, v in fails.items():
    print('==', k, len(v))
    for t in v: print('  ', *t)
ids = [x['id'] for x in rows]
assert len(ids) == len(set(ids)), 'dup ids'
old = set()
for f in glob.glob(os.path.join(OUT, '../../../inputs/*.csv')):
    for y in csv.DictReader(open(f)): old.add(y['id'])
print('ids clash:', [i for i in ids if i in old])
print('quote failures', bad, '; rows', len(rows), '; quotes', len(qs))
