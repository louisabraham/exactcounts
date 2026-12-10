import itertools, numpy as np
from fractions import Fraction
from math import factorial, prod
from moments import moments
def tables(n, c):
    # enumerate all r x c tables with row sums n and col sums c
    r = len(n)
    def rec(i, colrem):
        if i == r - 1:
            yield [list(colrem)] if sum(colrem) == n[i] else None; return
        def rows(j, left, cur):
            if j == len(c) - 1:
                if left <= colrem[j]: yield cur + [left]
                return
            for x in range(min(left, colrem[j]) + 1): yield from rows(j + 1, left - x, cur + [x])
        for row in rows(0, n[i], []):
            for rest in rec(i + 1, [a - b for a, b in zip(colrem, row)]):
                if rest is not None: yield [row] + rest
    yield from rec(0, list(c))
tab = [[3, 1, 2], [0, 4, 1], [2, 2, 3]]
n = [sum(x) for x in tab]; c = [sum(x) for x in zip(*tab)]; N = sum(n)
num = prod(factorial(a) for a in n) * prod(factorial(b) for b in c)
mom = [Fraction(0)] * 4; tot = Fraction(0)
for T in tables(n, c):
    p = Fraction(num, factorial(N) * prod(factorial(x) for row in T for x in row))
    x2 = sum(Fraction((N * T[i][j] - n[i] * c[j]) ** 2, N * n[i] * c[j]) for i in range(3) for j in range(3))
    tot += p
    for k in range(4): mom[k] += p * x2 ** k
print(tot, [float(x) for x in mom])
print([float(x) for x in moments(tab, 3)], moments(tab, 3) == mom)
tab2 = [[3, 1, 2, 0], [0, 4, 1, 2]]
print(moments(tab2,3)==moments([list(x) for x in zip(*tab2)],3))
