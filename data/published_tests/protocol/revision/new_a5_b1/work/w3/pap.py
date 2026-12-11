import json, sys, subprocess
rank, status, nt, nw, nr, field, note = sys.argv[1:8]
d = [dict(rank=rank, field=field, status=status, n_tests_on_counts=nt, n_with_counts=nw, n_recorded=nr, note=note, stratum="B")]
json.dump(d, open(f"json/p{rank}.json", "w"), ensure_ascii=False)
