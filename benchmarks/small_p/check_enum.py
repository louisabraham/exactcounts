"""Check of the C++ enumerator against a direct enumeration with Python fractions.

Random small multinomial tests (k = 2 to 5; chisq, llr, prob; probabilities
with ties) and random small tables (2 x 2 to 3 x 4). The two p-values must be
equal to 30 digits. usage: python3 check_enum.py   (a few seconds)
"""
import itertools
import math
import random
from fractions import Fraction

from common import mult_spec, run_enum, table_spec

RNG = random.Random(7)


def compositions(k, n):
    for bars in itertools.combinations(range(n + k - 1), k - 1):
        prev, x = -1, []
        for b in bars:
            x.append(b - prev - 1)
            prev = b
        x.append(n + k - 2 - prev)
        yield tuple(x)


def stat_value(y, pi, n, stat):
    """Exact value (a Fraction or a comparable key) of the statistic."""
    if stat == "chisq":
        return sum(Fraction(v * v) / q for v, q in zip(y, pi))  # X^2 = this / n - n
    if stat == "prob":
        w = Fraction(math.factorial(n))
        for v, q in zip(y, pi):
            w *= q ** v / math.factorial(v)
        return -w  # larger is more extreme
    # llr: compare prod (y_i / pi_i)^{y_i}
    w = Fraction(1)
    for v, q in zip(y, pi):
        w *= (Fraction(v) / q) ** v
    return w


def ref_mult(a, x, stat):
    d, n = sum(a), sum(x)
    pi = [Fraction(v, d) for v in a]
    sx = stat_value(x, pi, n, stat)
    tot = Fraction(0)
    for y in compositions(len(a), n):
        if stat_value(y, pi, n, stat) >= sx:
            w = Fraction(math.factorial(n))
            for v, q in zip(y, pi):
                w *= q ** v / math.factorial(v)
            tot += w
    return tot


def tables(rs, cs):
    if len(rs) == 1:
        yield (tuple(cs),)
        return
    r0 = rs[0]

    def rows(j, left):
        if j == len(cs) - 1:
            if left <= cs[j]:
                yield (left,)
            return
        for v in range(0, min(left, cs[j]) + 1):
            for rest in rows(j + 1, left - v):
                yield (v,) + rest

    for row in rows(0, r0):
        for t in tables(rs[1:], [c - v for c, v in zip(cs, row)]):
            yield (row,) + t


def tprob(t):
    n = sum(map(sum, t))
    rs, cs = [sum(r) for r in t], [sum(c) for c in zip(*t)]
    num = math.prod(map(math.factorial, rs)) * math.prod(map(math.factorial, cs))
    return Fraction(num, math.factorial(n) * math.prod(math.factorial(v) for r in t for v in r))


def ref_table(t):
    rs, cs = [sum(r) for r in t], [sum(c) for c in zip(*t)]
    p0 = tprob(t)
    return sum(q for q in map(tprob, tables(rs, cs)) if q <= p0)


def main():
    worst = 0.0
    m = 0
    for _ in range(60):
        k = RNG.randint(2, 5)
        a = [RNG.choice([1, 1, 2, 3, 5]) for _ in range(k)]
        n = RNG.randint(1, {2: 40, 3: 25, 4: 14, 5: 10}[k])
        stat = RNG.choice(["chisq", "llr", "prob"])
        x = [0] * k
        for _ in range(n):
            x[RNG.randrange(k)] += 1
        ref = ref_mult(a, x, stat)
        got = Fraction(run_enum(mult_spec(a, x, stat, 1e-6))["p"])
        worst = max(worst, float(abs(got - ref) / ref))
        m += 1
    for _ in range(40):
        r, c = RNG.choice([(2, 2), (2, 3), (2, 4), (3, 3), (3, 4)])
        t = [[RNG.randint(0, 4) for _ in range(c)] for _ in range(r)]
        if sum(map(sum, t)) == 0:
            continue
        ref = ref_table(t)
        got = Fraction(run_enum(table_spec(t, 1e-5))["p"])
        worst = max(worst, float(abs(got - ref) / ref))
        m += 1
    print(f"{m} cases, largest relative difference {worst:.1e}")
    assert worst < 1e-30


if __name__ == "__main__":
    main()
