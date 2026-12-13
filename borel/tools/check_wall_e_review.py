"""Independent check of the compact parity comparisons on exceptional walls.

Run with python -B and SymPy. No project routines are imported. We use
dominant Freudenthal recursion, Weyl orbit averaging on the dual variables
and real polynomial bounds by positive coefficients on mapped intervals.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial, isqrt, prod
import sympy as sp


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def shifted(row, add, k=1):
    return tuple(x + k * y for x, y in zip(row, add))


def between(c, a, b):
    """Signs of (1+t)^n p((a+bt)/(1+t)) for t in (0,infinity).

    Return values divided by binomial coefficients. Their convex hull
    contains the range over the closed interval. Use integer arithmetic
    inside the interval conversion, clearing denominators first.
    """
    n = len(c) - 1
    a, b = Q(a), Q(b)
    den = max(a.denominator, b.denominator)  # dyadic
    p, q = int(a * den), int(b * den)
    zz = [c[n]]
    for j in range(n - 1, -1, -1):
        h = c[j] * den ** (n - j)
        zz = [
            p * x + q * y + comb(n - j, i) * h
            for i, (x, y) in enumerate(zip(zz + [0], [0] + zz))
        ]
    return [Q(x, comb(n, i) * den**n) for i, x in enumerate(zz)]


def check_peak(row, var, tw):
    """All possible maximizing abscissae in one increasing zero chart."""
    assert all(row[j] == row[-j] for j in row)
    dim = sum(row.values())
    assert sum(j * j * a for j, a in row.items()) == dim * var
    assert sum(j**4 * a for j, a in row.items()) < 3 * dim * var**2
    x = sp.Symbol("x")
    P = sum(k * a * sp.chebyshevu(k - 1, x) for k, a in row.items() if k > 0)
    H = x * P - (1 - x * x) * P.diff(x)
    G = (1 - x * x) * P**2

    def poly(f):
        return [int(c) for c in reversed(sp.Poly(f, x).all_coeffs())]

    h, g, hp, p = map(poly, [H, G, H.diff(x), P])
    w = Q(27, 20) ** 2 / var
    assert w < 9
    lower = 1 - w / 2 + w * w / 24
    need = Q(sum(abs(k * a) for k, a in tw.items()) ** 2, 4)
    best = 0
    regions = [(Q(-1), Q(1))]
    for _ in range(28):
        candidates = []
        for a, b in regions:
            # All nonzero maxima of G must have H=0.
            v = between(h, a, b)
            if min(v) > 0 or max(v) < 0:
                continue
            z = between(g, a, b)
            best = max(best, z[0], z[-1])
            candidates.append((a, b, max(z)))
        regions = [(a, b) for a, b, u in candidates if u >= best]
        a, b = regions[0][0], regions[-1][1]
        if (
            best > need
            and a > lower
            and -1 < a < b < 1
            and min(between(hp, a, b)) > 0
            and min(between(p, a, b)) > 0
        ):
            return
        regions = [
            (u, v) for a, b in regions for u, v in ((a, (a + b) / 2), ((a + b) / 2, b))
        ]
    raise AssertionError("Peak failed to separate")


def verify(rank):
    # Dominant integral weights as simple coroot pairings.
    r = range(rank)
    matrix = 2 * sp.eye(rank)
    edges = [(0, 2), (1, 3)] + [(i, i + 1) for i in range(2, rank - 1)]
    for j, k in edges:
        matrix[j, k] = matrix[k, j] = -1
    A = tuple(tuple(map(int, row)) for row in matrix.tolist())
    div = int(matrix.det())
    B = tuple(tuple(map(int, row)) for row in (div * matrix.inv()).tolist())
    zero = (0,) * rank
    unit = lambda i: tuple(int(i == j) for j in r)

    def roots(seed):
        seen = set()
        todo = [seed]
        while todo:
            v = todo.pop()
            if v not in seen:
                seen.add(v)
                todo += [shifted(v, unit(i), -dot(v, A[i])) for i in r]
        return seen

    rr = sorted(v for v in roots(unit(0)) if min(v) >= 0)
    assert len(rr) == {6: 36, 7: 63, 8: 120}[rank]
    ax = B[0] if rank != 6 else shifted(B[0], B[-1])
    assert all(k % div == 0 for k in ax)
    ax = tuple(k // div for k in ax)
    per = next(a for a in rr if sum(dot(row, ax) * v for row, v in zip(A, a)) == 0)

    def dual(b):
        # No determinant signs and no denominator cancellation.
        seen = set()
        todo = [(ax, b)]
        while todo:
            v, w = todo.pop()
            if (v, w) not in seen:
                seen.add((v, w))
                for i in r:
                    i1 = shifted(v, unit(i), -dot(v, A[i]))
                    i2 = shifted(w, unit(i), -dot(w, A[i]))
                    todo.append((i1, tuple(s % 2 for s in i2)))
        return sorted(seen)

    plain = dual(zero)
    twist = dual(tuple(s % 2 for s in per)) if rank == 7 else []
    assert len(plain) == {6: 270, 7: 126, 8: 2160}[rank]
    if rank == 7:
        assert len(twist) == 3780

    def ht(v):
        return dot([dot(row, v) for row in B], [t + 2 for t in v])

    cut, norm = {6: (7, Q(2, 39)), 7: (4, Q(2, 133)), 8: (5, Q(1, 62))}[rank]

    def weights(v=zero, j=0):
        if norm * ht(v) >= div * cut:
            return
        yield v
        for i in range(j, rank):
            yield from weights(shifted(v, unit(i)), i)

    allw = sorted(weights(), key=ht)
    wanted = [
        v for v in allw if v != zero and (rank != 6 or (v[0], v[2]) == (v[5], v[4]))
    ]
    assert len(wanted) == {6: 21, 7: 243, 8: 30}[rank]

    @lru_cache(None)
    def orbit_size(mu):
        # Product of positive root heights for stabilizer order
        # is unnecessary. Enumerate its parabolic via connected factors.
        def order(nodes):
            if not nodes:
                return 1
            comp = {next(iter(nodes))}
            while True:
                new = comp | {j for j in nodes if any(A[j][i] < 0 for i in comp)}
                if comp == new:
                    break
                comp = new
            pos = sum(all(v[i] == 0 for i in r if i not in comp) for v in rr)
            l = len(comp)
            if pos == l * (l + 1) // 2:
                o = factorial(l + 1)
            elif pos == l * (l - 1):
                o = 2 ** (l - 1) * factorial(l)
            else:
                o = {36: 51840, 63: 2903040, 120: 696729600}[pos]
            return o * order(nodes - comp)

        return order(set(r)) // order({i for i in r if mu[i] == 0})

    assert min(orbit_size(unit(i)) for i in r) == {6: 27, 7: 56, 8: 240}[rank]

    def dominant(v):
        while min(v) < 0:
            i = v.index(min(v))
            v = shifted(v, A[i], -v[i])
        return v

    top = max(map(ht, allw))
    rev = {v: Counter() for v in allw}
    for v in allw:
        for a in rr:
            l = dot(v, a)
            b = tuple(dot(row, a) for row in A)
            for j in range(1, 1 + isqrt(top // div) + 1):
                w = dominant(shifted(v, b, j))
                if ht(w) > top:
                    break
                assert ht(w) > ht(v)
                rev[w][v] += 2 * div * (l + 2 * j)
            else:
                raise AssertionError("Increase j bound")

    @lru_cache(None)
    def frequencies(v, sg):
        d = twist if sg else plain
        vals = Counter()
        for a, b in d:
            vals[dot(v, a)] += (-1) ** dot(v, b)
        assert all(k * orbit_size(v) % len(d) == 0 for k in vals.values())
        return {i: k * orbit_size(v) // len(d) for i, k in vals.items()}

    twisted = 0
    for lam in wanted:
        m = Counter()
        pm, tm = Counter(), Counter()
        faithful = rank == 7 and any(dot(row, lam) % div for row in B)
        twisted += int(faithful)
        for v in reversed(allw):
            if v == lam:
                c = 1
            elif not m[v]:
                continue
            else:
                c, rem = divmod(m[v], ht(lam) - ht(v))
                assert rem == 0 and c > 0
            for w, f in rev[v].items():
                m[w] += c * f
            for k, b in frequencies(v, False).items():
                pm[k] += c * b
            if faithful:
                for k, b in frequencies(v, True).items():
                    tm[k] += c * b
        assert sum(pm.values()) == prod(Q(dot(lam, a) + sum(a), sum(a)) for a in rr)
        check_peak(pm, norm * ht(lam) / div, tm)
    assert twisted == (116 if rank == 7 else 0)
    print(
        "E%d ordinary %d twisted %d passed" % (rank, len(wanted), twisted), flush=True
    )


if __name__ == "__main__":
    for rank in (6, 7, 8):
        verify(rank)
