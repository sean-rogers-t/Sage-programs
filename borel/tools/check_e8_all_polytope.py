"""Exact E8 permutohedron volumes and branch data, using the simple-root lattice."""

from fractions import Fraction
from math import factorial
from functools import lru_cache

I = tuple(range(1, 9))
edges = ((1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4))
near = {i: {j for j in I if (i, j) in edges or (j, i) in edges} for i in I}


def without(S, j):
    return tuple(i for i in S if i != j)


def roots():
    roots = [tuple(int(i == j) for i in I) for j in I]
    seen = set(roots)
    for x in roots:
        for j in I:
            y = list(x)
            y[j - 1] = sum(x[i - 1] for i in near[j]) - x[j - 1]
            if tuple(y) not in seen:
                seen.add(tuple(y))
                roots.append(tuple(y))
    assert len(roots) == 240
    return [x for x in roots if min(x) >= 0]


pos = roots()
assert len(pos) == 120


def heights(S):
    subset = [x for x in pos if all(i in S or not x[i - 1] for i in I)]
    h = {i: Fraction(sum(x[i - 1] for x in subset), 2) for i in S}
    for i in S:
        assert 2 * h[i] - sum(h[j] for j in near[i].intersection(S)) == 1
    return h


@lru_cache(None)
def v(S):
    if not S:
        return Fraction(1)
    h = heights(S)
    return sum(h[i] * v(without(S, i)) for i in S)


W = 696729600
N = W * v(I)
facets = {j: W * v(without(I, j)) for j in I}
L = sum(facets.values())
assert N == sum(heights(I)[i] * facets[i] for i in I)
assert all(x.denominator == 1 for x in [N, L, *facets.values()])
assert N == 17667869767833600 and L == 460141391001600
assert N / factorial(8) == 438191214480
print("E8: volume", N, "angular sum", L, "breakdown", list(map(int, facets.values())))
print("normalized volume / 8!", N / factorial(8))
for d in [2, 4, 6, 8]:
    n = N * d**8
    s = L * d**7
    branch = 8 * n
    genus = 1 + (7 * n - s) / 2
    assert genus.denominator == 1 and genus > 0
    assert branch + (n - s) - 2 * n == 2 * genus - 2
    print("d", d, "degree", n, "poles", s, "branch", branch, "genus", genus)
