"""Runs the measurements. Output: results/tails_time.jsonl, tails_count.jsonl,
merge.jsonl, merge_check.jsonl (p-values of the core), growth.jsonl, ranks_count.jsonl,
ranks_time.jsonl, ranks_model.jsonl (each run writes its file again).
Each driver uses one thread; --jobs drivers run at the same time.
usage: python3 run.py [PREFIX ...] [--jobs 3]
  PREFIX: start of the names of the output files, e.g. tails or ranks_model
  (default: all)
"""
import argparse
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def tails_jobs():
    series = [("mn", s, st, 1e7) for s, st in [("1,1,1", "chisq"), ("0.5,0.3,0.2", "chisq"), ("0.8,0.15,0.05", "chisq"),
                                               ("0.5,0.3,0.2", "prob")]]
    series += [("mn", s, st, 1e7) for s, st in [("1,1,1,1", "chisq"), ("0.4,0.3,0.2,0.1", "chisq"),
                                                ("0.7,0.2,0.07,0.03", "chisq"), ("0.4,0.3,0.2,0.1", "prob")]]
    series += [("t23", s, st, 1e7) for s, st in [("1,1,1", "chisq"), ("5,3,2", "chisq"), ("18,1,1", "chisq"),
                                                 ("5,3,2", "prob")]]
    out = []
    for fam, s, st, nmax in series:
        out.append(("tails_time", ["tails", fam, s, st, str(nmax), "5"]))
        out.append(("tails_count", ["tails_counted", fam, s, st, str(nmax), "8"]))
    return out


def merge_jobs():
    out = []
    for shape, nmax in [((2, 6), 6144), ((3, 4), 768), ((4, 4), 192), ((3, 6), 192)]:
        for margins in ("unequal", "rows", "equal"):
            for stat in ("chisq", "prob"):
                args = [str(shape[0]), str(shape[1]), margins, stat, str(nmax)]
                out.append(("merge", ["merge_counted"] + args))
                out.append(("merge_check", ["merge"] + args))
    # equal margins and X^2: larger N, for the growth of the merge factor
    for shape, nmax in [((2, 6), 12288), ((3, 4), 3072), ((4, 4), 768), ((3, 6), 768)]:
        out.append(("growth", ["merge_counted", str(shape[0]), str(shape[1]), "equal", "chisq", str(nmax)]))
    return out


def ranks_jobs():
    out = []
    for k in (10, 30):
        for levels, f1 in (("balanced", 0.5), ("skewed", 0.5), ("balanced", 0.25)):
            out.append(("ranks_count", ["ranks_counted", "dp", str(k), levels, str(f1)]))
            out.append(("ranks_time", ["ranks", "dp", str(k), levels, str(f1)]))
    for k in (3, 5, 7, 10, 30):
        out.append(("ranks_model", ["ranks", "model", str(k), "balanced", "0.5"]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", nargs="*", default=[])
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    jobs = [j for j in tails_jobs() + merge_jobs() + ranks_jobs() if j[0].startswith(tuple(a.what or [""]))]
    subprocess.run([str(HERE / "build.sh")], check=True)
    t0 = time.time()
    done = []

    def run(job):
        name, cmd = job
        r = subprocess.run([str(HERE / "build" / cmd[0])] + cmd[1:], capture_output=True, text=True)
        done.append(job)
        print(f"{time.strftime('%H:%M:%S')} {len(done)}/{len(jobs)} {time.time() - t0:.0f} s: {' '.join(cmd)}"
              + ("" if r.returncode == 0 else f" FAILED {r.stderr[-300:]}"), flush=True)
        return name, r.stdout

    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(run, jobs))
    for name in dict.fromkeys(n for n, _ in res):
        (RES / f"{name}.jsonl").write_text("".join(o for n, o in res if n == name))


if __name__ == "__main__":
    main()
