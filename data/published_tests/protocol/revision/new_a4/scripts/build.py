import csv,json,os,glob,sys
S='/private/tmp/claude-502/-Users-louis-code-fast-multinomial/f33bcc18-8af3-41af-8611-853149f8a83b/scratchpad/a4/'
OUT='/Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/new_a4/'
BASE='/Users/louis/code/fast-multinomial/data/published_tests/'
exec(open(S+'lib.py').read())
for f in sorted(glob.glob(S+'spec/*.py'),key=lambda x:int(os.path.basename(x)[:-3])):
    exec(open(f).read())
hdr=next(csv.reader(open(BASE+'inputs/random_pmc.csv')))+['method_quote','method_quote_location']
# count rows per paper
cnt={}
for r in ROWS: cnt[r['_rank']]=cnt.get(r['_rank'],0)+1
with open(OUT+'new_rows.csv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=hdr,extrasaction='ignore'); w.writeheader()
    for r in ROWS:
        if r['counts'] and r['counts_public']=='true':
            r['counts']=json.dumps(json.loads(r['counts'].replace("'",'"')))
        if r['null_probs']:
            r["null_probs"]=json.dumps(json.loads(r["null_probs"]))
        w.writerow(r)
ph=next(csv.reader(open(BASE+'protocol/random_pmc/papers.csv')))+['stratum']
with open(OUT+'papers.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(ph)
    for p in sorted(PAPERS,key=lambda p:p['rank']):
        w.writerow([p['rank'],p['pmcid'],p['doi'],p['year'],p['journal'],p['field'],p['status'],p['n_tests_on_counts'],p['n_with_counts'],cnt.get(p['rank'],0),p['note'],'A'])
print(len(ROWS),'rows',len(PAPERS),'papers')
