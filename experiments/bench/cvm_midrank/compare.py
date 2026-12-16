"""Two-sample Cramer-von Mises test with ties: W^2 on the cumulative counts
(exactcounts.cvm_test) against the statistic U on the mid-ranks.

U is the statistic of scipy.stats.cramervonmises_2samp and of cvm_test_2sample
in the Rust library anofox-statistics 0.5.0 (28 October 2026), whose p-value is
exact given the ties. U is computed here from its definition,
U = m sum (r_i - i)^2 + n sum (s_j - j)^2, and its p-value by full enumeration.
Writes results.json next to this file.
"""
import json
import math
import random
from pathlib import Path

import exactcounts as ec

HERE = Path(__file__).resolve().parent


def first_rows(c, n):
    """All the first rows of total n of a 2 x k table with column totals c."""
    if len(c) == 1:
        if 0 <= n <= c[0]:
            yield (n,)
        return
    for a in range(max(0, n - sum(c[1:])), min(c[0], n) + 1):
        for rest in first_rows(c[1:], n - a):
            yield (a,) + rest


def four_u(x, y):
    """4 U, an integer: twice the mid-ranks are integers."""
    m, n = sum(x), sum(y)
    done = i = j = s = 0
    for a, b in zip(x, y):
        r2 = 2 * done + a + b + 1
        s += m * sum((r2 - 2 * (i + t)) ** 2 for t in range(1, a + 1))
        s += n * sum((r2 - 2 * (j + t)) ** 2 for t in range(1, b + 1))
        i, j, done = i + a, j + b, done + a + b
    return s


def main():
    rng = random.Random(1)
    tables = equal = level = 0
    while tables < 1000:
        k = rng.randint(2, 5)
        x = [rng.randint(0, 6) for _ in range(k)]
        y = [rng.randint(0, 6) for _ in range(k)]
        c = [a + b for a, b in zip(x, y)]
        if min(c) == 0 or sum(x) == 0 or sum(y) == 0:
            continue
        u = four_u(x, y)
        tail = sum(math.prod(map(math.comb, c, z)) for z in first_rows(c, sum(x))
                   if four_u(z, [a - b for a, b in zip(c, z)]) >= u)
        p_rank = tail / math.comb(sum(c), sum(x))
        r = ec.cvm_test(x, y=y)
        assert r.exact
        tables += 1
        equal += abs(p_rank - r.pvalue) < 1e-9
        level += (p_rank < 0.05) != (r.pvalue < 0.05)
    out = dict(tables=tables, equal=equal, different_decision=level)
    (HERE / "results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(out)


if __name__ == "__main__":
    main()
