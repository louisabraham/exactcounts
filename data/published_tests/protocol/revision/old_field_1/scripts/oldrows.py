# usage: python3 -I oldrows.py <base> <audit> [doi]  -> compact dump of old rows
import csv,sys
base,a=sys.argv[1],sys.argv[2]; d=sys.argv[3] if len(sys.argv)>3 else None
for x in csv.DictReader(open(f'{base}/inputs/{a}.csv')):
    if d and x['doi']!=d: continue
    print(x['id'],'|',x['doi'],'|',x['test_family'],'|',x['test_reported'],'|',x['method_reported'],'|',x['counts'][:80],'|p=',x['reported_p'],'|',x['reported_statistic'],'| cp=',x.get('counts_public',''),'|',x['notes'][:200])
