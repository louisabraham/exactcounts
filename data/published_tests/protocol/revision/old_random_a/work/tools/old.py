import csv,sys
R=sys.argv[1]
for x in csv.DictReader(open('/Users/louis/code/fast-multinomial/data/published_tests/inputs/random_pmc.csv')):
    if x['id'].split('-')[1]==R:
        print(x['id'],'|',x['test_reported'],'|',x['method_reported'],x['exact_stat'],'|',x['software_reported'],'|',x['counts'] or (x['k_paper'],x['r_paper'],x['n_paper']),'|p=',x['reported_p'],'|',x['data_source'],'|',x['notes'][:250])
for x in csv.DictReader(open('/Users/louis/code/fast-multinomial/data/published_tests/protocol/random_pmc/papers.csv')):
    if x['rank']==R: print(x)
