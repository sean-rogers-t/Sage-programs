"""E7 leading sign divisor. Orbit and transverse stationary-point checks."""
import sympy as sp
from collections import Counter
from math import prod
from fractions import Fraction as Fr
from check_e7_all_minimum import comps, order, G, N
from check_e7_all_minimum import I as nodes
from functools import lru_cache

I = range(5)
simple = [tuple(int(i == j) - int(i + 1 == j) for j in I) for i in range(4)] + [
    (0, 0, 0, 1, 1)
]


def dot(w, v):
    return sum(i * j for i, j in zip(w, v))


def dem(w, i, m):
    return tuple(u - 2 * m * r for u, r in zip(w, simple[i]))


def word():
    w = (8, 6, 4, 2, 0)
    o = []
    while True:
        a = [i for i in I if dot(w, simple[i]) > 0]
        if not a:
            break
        i = a[0]
        o.append(i)
        w = dem(w, i, dot(w, simple[i]) // 2)
    return o


longest = word()
assert len(longest) == 20


@lru_cache(None)
def char(w):
    V = {w: 1}
    for i in longest:
        d = Counter()
        for v, g in V.items():
            n = dot(v, simple[i]) // 2
            for j in range(min(0, n + 1), max(0, n + 1)):
                d[dem(v, i, j)] += g if n >= 0 else -g
        V = {a: b for a, b in d.items() if b}
    assert min(V.values()) > 0
    return V


def axial(w):
    f = Counter()
    h = Counter()
    for v, g in char(w).items():
        f[sum(v)] += g
        h[sum(v)] += g * (v[0] - v[1]) ** 2
    return f, h


spin = (1, 1, 1, 1, 1)
O = (1, 1, 1, 1, -1)
V = (2, 0, 0, 0, 0)


def mul(a, b):
    return tuple(x + y for x, y in zip(a, b))


def test(d):
    W = tuple(u * d for u in spin)
    f, h = axial(W)
    g, _ = axial(O)
    r, _ = axial(V)
    b, _ = axial(mul(W, O))
    c, _ = axial(mul(W, V))

    def tr(A, s):
        return sum(v * t ** (u + s) for u, v in A.items())

    t = sp.Symbol("t")
    f0 = tr(f, 5 * d)
    A = tr(h, 5 * d)
    g0 = f0 * tr(g, 5) - tr(b, 5 * d + 5)
    r0 = f0 * tr(r, 2) - tr(c, 5 * d + 2)

    def D(a, b):
        return t * a.diff(t) - b * a

    def P(q):
        return sp.Poly(q, t, modulus=1009)

    R = P(D(f0, 5 * d)).exquo(P(t ** (2 * d)))
    assert R.gcd(R.diff()).degree() == 0
    a = 4 * D(g0, 5 * d + 5) * r0 + 3 * D(r0, 5 * d + 2) * g0
    Z = P(a * A * g0 * r0 * f0 * t * (t**4 - 1))
    val = R.quo(R.gcd(Z))
    assert val.degree() == 8 * d - 4
    print(
        "D5",
        d,
        "dimension",
        sum(f.values()),
        "good axial roots",
        val.degree(),
        flush=True,
    )


def orbit(i, j, d):
    a, b = (sum(x * y for x, y in zip(G[k], d)) for k in (i, j))
    x = [int(k == i) * b - int(k == j) * a for k in nodes]
    while min(x) < 0:
        k = next(i for i in nodes if x[i - 1] < 0)
        x = [v - x[k - 1] * (2 * (k == j) - (j in N[k])) for v, j in zip(x, nodes)]
    T = [i for i in nodes if not x[i - 1]]
    n = 1451520 // prod(order(t) for t in comps(T))
    assert all(any(d[k - 1] for k in R) for R in comps(set(nodes) - {i, j}))
    assert all(d[k - 1] or N[k] - {i, j} for k in (i, j))
    return tuple(Fr(c, sum(x)) for c in x), n * (a + b)


def finite():
    def wt(S):
        return tuple(int(str(k) in S) for k in nodes)

    assert [a + b for a, b in zip(G[1], G[2])] == [8, 11, 14, 20, 15, 10, 5]
    assert all(a <= b < 2 * a for a, b in zip(G[1], G[2]))
    assert G[1][0] == G[2][0] and all(a < b for a, b in zip(G[1][1:], G[2][1:]))
    assert (G[2][0], G[2][1], G[7][0], G[7][1]) == (4, 7, 2, 3)
    assert 1451520 // order((3, 4, 5, 6, 7)) == 2016
    assert 1451520 // order((1, 3, 4, 5, 6)) == 2016
    for S, expected in [
        ("3", 39240),
        ("5", 66780),
        ("6", 40544),
        ("67", 72324),
        ("17", 32256),
    ]:
        pairs = [(1, 2), (2, 7), (1, 7)] if S != "17" else [(1, 3)]
        sums = {}
        for i, j in pairs:
            u, m = orbit(i, j, wt(S))
            sums[u] = max(sums.get(u, 0), m)
        assert sum(sums.values()) == expected
        print("support", S, "lower bound", sum(sums.values()))
    assert orbit(2, 7, wt("1"))[1] == 1728
    assert orbit(1, 7, wt("2"))[1] == 5292
    assert orbit(1, 2, wt("7"))[1] == 10080
    assert min(32 * 1728 * 2, 16 * 5292, 7 * 5292, 32 * 10080 * 2, 2016 * 16) > 31752


if __name__ == "__main__":
    finite()
    for d in range(1, 7):
        test(d)
