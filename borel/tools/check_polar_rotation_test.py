"""Exact checks for POLAR_ROTATION_TEST.md. Run with Python + SymPy.
Optional --polytopes in sage -python independently verifies projected volumes.
"""
import argparse
from functools import lru_cache
from itertools import product, combinations
from math import prod, factorial, gcd
import sympy as sy

m = sy.Symbol("m")


# A flat is encoded by 5 coordinates in {+1,-1,+/-2,...}; +/-1 are pinned, +/-j (j>=2) is z_j^{+/-1}.
def flats(n, seq=(), size=1):
    if len(seq) == n:
        if all(seq.count(x) != 1 for x in (1, -1)):
            yield seq
        return
    for x in (*range(-size, 0), *range(1, size + 2)):
        yield from flats(n, seq + (x,), max(size, x))


def sat(f):
    d = 0
    for j, (i, k) in enumerate(combinations(range(len(f)), 2)):
        a, b = f[i], f[k]
        if a == b:
            d |= 1 << (4 * j)
        if a == (-b if abs(b) > 1 else b):
            d |= 1 << (4 * j + 1)
    for i, x in enumerate(f):
        if abs(x) == 1:
            d |= 1 << (40 + 2 * i + (x < 0))
    return d


def dim(f):
    return max([1] + list(f)) - 1


def vol(f):
    s = dim(f)
    if not s:
        return 1
    b = [sum(abs(x) == j + 2 for x in f) for j in range(s)]
    return factorial(s) * 2**s * prod(b) - (2 ** (2 * s - 1) if sum(b) == 5 else 0)


def exactD():
    allf = sorted(flats(5), key=dim)
    print(len(allf))
    bits = {f: sat(f) for f in allf}
    assert len(set(bits.values())) == len(allf)
    exact = {}
    polys = [[[0] * 6 for _ in range(2)] for _ in range(2)]
    for f in allf:
        s = dim(f)
        e = [int(s == 0), (-1) ** s * vol(f)]
        for g, (b0, b1) in exact.items():
            if bits[f] & bits[g] == bits[f]:
                e[0] -= b0
                e[1] -= b1
        exact[f] = tuple(e)
        for j, a in enumerate(e):
            polys[j][0][s] += a
            polys[j][1][s] += a * 2 ** int(1 in f) * int(-1 not in f)
    return [
        [sy.expand(sum(a * m**i for i, a in enumerate(row)) / 2) for row in pair]
        for pair in polys
    ]


def blocks(n, prefix=()):
    if len(prefix) == n:
        yield prefix
        return
    for x in range(max(prefix, default=-1) + 2):
        yield from blocks(n, prefix + (x,))


def exactA():
    exact = {}
    v = 0
    for f in sorted(blocks(5), key=max):
        s = max(f)
        e = (-2) ** s
        for g, b in exact.items():
            if len(set(zip(f, g))) == s + 1:
                e -= b
        exact[f] = e
        v += e * m**s
    return v


from itertools import product, combinations
from math import gcd

R = [(2, 0, 0), (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]


def det3(a, b, c):
    return abs(
        sum(a[i] * (b[i - 2] * c[i - 1] - b[i - 1] * c[i - 2]) for i in range(3))
    )


def ix(m, q):
    a = [tuple((m if k == 2 else 1) * x for x in v) for v, k in zip(R, q) if k]
    return gcd(*(det3(*v) for v in combinations(a, 3)))


def projections(q):
    # partition coordinates modulo ± by constraints
    rel = [(i,) for i in range(3)]
    parent = list(range(3))
    for v, u in zip(R, q):
        if u:
            a = [j for j, x in enumerate(v) if x]
            if len(a) == 2:
                i, j = map(parent.__getitem__, a)
                parent = [i if p == j else p for p in parent]
    tangent = [
        v
        for v in product((0, 1, -1), repeat=3)
        if all(not u or sum(a * b for a, b in zip(v, w)) == 0 for u, w in zip(q, R))
    ]
    return [
        sum(k for j, k in enumerate((3, 1, 1)) if parent[j] == p)
        for p in set(parent)
        if any(v[parent.index(p)] for v in tangent)
    ]


@lru_cache(None)
def data(q):
    b = projections(q)
    s = len(b)
    r = 3 - s
    # gcd rank-r minors grouped by number of m-scaled rows
    det = {
        0: lambda: 1,
        1: lambda v: abs(v[0]),
        2: lambda v, w: abs(v[0] * w[1] - v[1] * w[0]),
        3: det3,
    }[r]
    minors = []
    for rows in combinations([j for j, a in enumerate(q) if a], r):
        for cols in combinations(range(3), r):
            d = det(*[tuple(R[i][j] for j in cols) for i in rows])
            if d:
                minors.append((d, sum(q[i] == 2 for i in rows)))
    assert minors
    V = factorial(s) * 2**s * prod(b) - (2 ** (2 * s - 1) if sum(b) == 5 else 0)
    return s, V, minors


def Euler(m, spin):
    total = 0
    for q in product(range(3), repeat=7):
        s, V, minors = data(q)
        ix = gcd(*(d * m**a for d, a in minors))
        total += (-1) ** q.count(2) * ix * ((-m) ** s * V if spin else int(s == 0))
    return total


def rank(a):
    return min(2, len(a))


def EulerA(m):
    total = 0
    for q in product(range(3), repeat=3):
        a = rank([u for u in q if u == 1])
        r = rank([u for u in q if u])
        total += (-1) ** q.count(2) * m ** (r - a) * (-2 * m) ** (2 - r)
    return total


def projections_direct():
    from sage.all import Polyhedron

    # Up to permuting letters and changing signs, every projected twice-spin
    # demicube is obtained from an ordinary partition of some r<=5 into
    # free blocks, with all other coordinates discarded.
    profiles = {
        tuple(sorted(sum(abs(x) == j + 2 for x in f) for j in range(dim(f)))): f
        for f in flats(5)
    }
    for b, f in profiles.items():
        if not b:
            continue
        for sign in (-1, 1):
            vertices = []
            for v in product((-1, 1), repeat=5):
                if prod(v) != sign:
                    continue
                vertices.append(
                    tuple(sum(v[sum(b[:i]) : sum(b[: i + 1])]) for i in range(len(b)))
                )
            assert Polyhedron(vertices=vertices).volume() * factorial(len(b)) == vol(f)
    print("Independent demicube projection volumes passed.")


def check():
    d = exactD()
    assert d == [
        [
            -480 * m**5 + 1440 * m**4 - 1600 * m**3 + 800 * m**2 - 171 * m + 11,
            -480 * m**5 + 1440 * m**4 - 1600 * m**3 + 800 * m**2 - 141 * m + 1,
        ],
        [
            -28800 * m**5
            + 50880 * m**4
            - 30240 * m**3
            + 7080 * m**2
            - 595 * m
            + 11,
            -28800 * m**5
            + 50880 * m**4
            - 30240 * m**3
            + 7080 * m**2
            - 535 * m
            + 1,
        ],
    ]
    a = exactA()
    assert a == 360 * m**4 - 600 * m**3 + 300 * m**2 - 45 * m + 1
    # Independent three-cycle restrictions. Index by gcd of maximal minors.
    # Polynomials on parity classes have degree at most 5 by the text.
    assert sy.expand(EulerA(m)) == 12 * m**2 - 9 * m + 1
    for spin in (0, 1):
        for start in (1, 2):
            test = sy.interpolate(
                [(i, Euler(i, spin)) for i in range(start, start + 8, 2)], m
            )
            assert (
                sy.expand(
                    test
                    - (
                        (
                            [
                                -4 * (m - 1) * (5 * m**2 - 5 * m + 1),
                                -2 * (10 * m**3 - 20 * m**2 + 12 * m - 1),
                            ],
                            [
                                -4 * (108 * m**3 - 102 * m**2 + 23 * m - 1),
                                -2 * (216 * m**3 - 204 * m**2 + 46 * m - 1),
                            ],
                        )[spin][start - 1]
                    )
                )
                == 0
            )
            assert all(
                int(c) % 3 == 0
                for c in sy.Poly(2 * d[spin][start - 1] - test, m).all_coeffs()
            )
    assert all(int(c) % 3 == 0 for c in sy.Poly(a - EulerA(m), m).all_coeffs())
    for n in range(1, 7):
        e0, e2 = [int(p[1 - n % 2].subs(m, n)) for p in d]
        eA = int(a.subs(m, n)) * (1 - n)
        assert (e0 % 3 == 0) == (n % 6 == 1)
        assert (e2 % 3 == eA % 3 == 0) == (n % 6 == 4)
    print(
        "Full signed partitions, independent fixed-torus congruences and totals passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--polytopes", action="store_true")
    args = p.parse_args()
    check()
    if args.polytopes:
        projections_direct()
