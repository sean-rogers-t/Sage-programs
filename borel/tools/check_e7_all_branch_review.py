"""Independent radial degree and support tests for E7_ALL_BRANCH_REVIEW.md.

No dependence on the angular model or its verification code.
Only Python's standard library is used.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt

# Twice the inverse Cartan matrix, Bourbaki numbering.
B = [
    [4, 4, 6, 8, 6, 4, 2],
    [4, 7, 8, 12, 9, 6, 3],
    [6, 8, 12, 16, 12, 8, 4],
    [8, 12, 16, 24, 18, 12, 6],
    [6, 9, 12, 18, 15, 10, 5],
    [4, 6, 8, 12, 10, 8, 4],
    [2, 3, 4, 6, 5, 4, 3],
]
I = range(7)
EDGES = [(0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6)]
C = [[2*(i == j)-((i, j) in EDGES or (j, i) in EDGES) for i in I] for j in I]


def unit(i):
    return tuple(int(j == i) for j in I)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def rank(rows):
    # Fraction-free elimination.
    piv = {}
    for v in rows:
        for i, b in piv.items():
            if v[i]:
                v = tuple(b[i]*x-v[i]*y for x, y in zip(v, b))
                g = gcd(*v)
                if g:
                    v = tuple(x//g for x in v)
        if any(v):
            piv[next(i for i in I if v[i])] = v
    return len(piv)


def inactive_orbit(i, S):
    todo = [unit(i)]
    done = set(todo)
    for v in todo:
        for j in I:
            if j not in S and v[j]:
                u = tuple(x-v[j]*c for x, c in zip(v, C[j]))
                if u not in done:
                    done.add(u)
                    todo.append(u)
    return done


def generated(i, S):
    seen = set(S)-{i}
    while True:
        new = {k for j in seen for k in I if k != i and C[j][k] == -1}
        if not new-seen:
            return len(seen)
        seen |= new


def upper_cert():
    # Bound by the ball, using an independent rational estimate on pi.
    assert (768*F(355, 113)**3)**2 < 2*17000**2
    assert 17000*23**7 < 7*2**17*16**7
    assert 24**7 < 2*23**7 and 2**7 < 2**22


def verify():
    assert all(dot(C[i], B[j]) == 2*(i == j) for i in I for j in I)
    bounds = [range(1+isqrt(B[i][i])) for i in I]
    roots = [v for v in product(*bounds)
             if sum(x*x for x in v)-sum(v[i]*v[j] for i, j in EDGES) == 1]
    assert len(roots) == 63
    supports, simple, minimum, ratio = 0, 0, 10**5, 10**5
    for r in range(2, 8):
        for S in combinations(I, r):
            layer = [v for v in roots if sum(v[i] for i in S) == 1]
            assert rank(layer) == 7
            if len(layer) == 7:
                simple += 1
                continue
            supports += 1
            used = set()
            w = [0]*7
            for i in I:
                m = rank(v for v in layer if not v[i])
                assert m == generated(i, S)
                if m != 6:
                    continue
                orbit = inactive_orbit(i, S)
                assert not used.intersection(orbit)
                for u in orbit:
                    assert gcd(*u) == 1
                    assert min(dot(u, g) for g in layer) == 0
                    assert rank(g for g in layer if not dot(u, g)) == 6
                    assert all(dot(u, B[j]) == B[j][i] for j in S)
                w[i] = len(orbit)
                used.update(orbit)
            for j in S:
                m = F(dot(w, B[j]), 2)
                minimum = min(minimum, m)
                ratio = min(ratio, 2*m*m/B[j][j])
    assert (supports, simple) == (103, 17)
    assert minimum == F(23, 2) and ratio == F(450, 7)
    upper_cert()
    print('E7 direct root shell: 63 positives, 103 mixed, 17 simple multiactive.')
    print('Minimum facet coefficient:', minimum, 'minimum squared ratio:', ratio)


if __name__ == "__main__":
    verify()
