"""Independent E8 PBW and angular moment audit.

Run python -B tools/check_e7_all_edges_review.py from borel.
No SageMath tables are loaded.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import prod

import sympy as sp


# Index all simple coordinates 0,...,7 in Bourbaki order.
E = [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (1, 3)]
nodes = tuple(range(8))
neighbors = tuple(frozenset(x for e in E if i in e for x in e if x != i) for i in nodes)
unit = tuple(tuple(int(i == j) for i in nodes) for j in nodes)
zero = (0,) * 8
A = sp.Matrix(8, 8, lambda i, j: 2 * int(i == j) - int(i in neighbors[int(j)]))
inv = A.inv()
assert min(inv.diagonal()) == 2 and min(inv) == 2 and A.det() == 1


def code(S):
    return "".join(str(i + 1) for i in sorted(S))


def add(*args):
    return tuple(map(sum, zip(*args)))


def change(a, i, k):
    return (*a[:i], a[i] + k, *a[i + 1 :])


def pairing(a, i):
    return 2 * a[i] - sum(a[j] for j in neighbors[i])


def positive():
    seen = set()
    todo = [unit[0]]
    while todo:
        a = todo.pop()
        if a in seen:
            continue
        seen.add(a)
        for i in nodes:
            todo.append(change(a, i, -pairing(a, i)))
    assert len(seen) == 240 and all(min(a) >= 0 or max(a) <= 0 for a in seen)
    return [a for a in seen if min(a) >= 0]


roots = positive()
assert len(roots) == 120
support = lambda a: frozenset(i for i in nodes if a[i])
height = lambda a, I: sum(a[i] for i in I)


def blocks(X):
    X = frozenset(X)
    while X:
        B = frozenset([min(X)])
        while Z := X.intersection(set().union(*(neighbors[i] for i in B))) - B:
            B |= Z
        X -= B
        yield B


@lru_cache(None)
def char(R, b, k):
    """Demazure operators for the angular character with all incident labels k."""
    if not R:
        return Counter([zero])
    # A reduced word for the longest element by following a regular weight.
    y = [1] * 8
    steps = []
    while any(y[j] > 0 for j in R):
        j = max(j for j in R if y[j] > 0)
        for i in neighbors[j]:
            y[i] += y[j]
        y[j] *= -1
        steps.append(j)
    assert len(steps) == sum(support(a) <= R for a in roots)
    D = Counter([zero])
    for j in steps:
        tmp = Counter()
        for a, m in D.items():
            n = k * int(j in neighbors[b]) - pairing(a, j)
            for h in range(min(n + 1, 0), max(n + 1, 0)):
                tmp[change(a, j, h)] += m if n >= 0 else -m
        D = tmp
    assert min(D.values()) >= 0 and D[zero] == 1
    return +D


@lru_cache(None)
def layers(B, i):
    I = neighbors[i] & B
    R = B - I - {i}
    U = Counter()
    V = Counter()
    for b in I:
        for a, m in char(R, b, 1).items():
            U[change(a, b, 1)] += m
        for a, m in char(R, b, 2).items():
            V[change(a, b, 2)] += m
    # Positive roots through i seen by the unrestricted PBW character.
    low = Counter()
    high = Counter()
    for a in roots:
        if a[i] and support(a) <= B and height(a, I) <= 2:
            assert a[i] == 1
            if height(a, I) == 1:
                low[change(a, i, -1)] += 1
            elif height(a, I) == 2:
                high[change(a, i, -1)] += 1
            else:
                assert a == unit[i]
    assert low == U
    sym = Counter(
        add(a, b) for a, b in combinations_with_replacement(low.elements(), 2)
    )
    assert sym == V + high, (code(B), i + 1)
    return True


def moments(R, b):
    ends = [j for j in R if len(neighbors[j] & R) <= 1]
    assert len(ends) == min(2, len(R))
    # Orient the A chain so the attachment is at the nearer end if possible.
    first = min(ends, key=lambda j: j not in neighbors[b])
    (attach,) = neighbors[b] & R
    N = len(R) + 1
    pos = 1
    seen = set()
    cur = first
    while cur != attach:
        seen.add(cur)
        (cur,) = (neighbors[cur] & R) - seen
        pos += 1
    if pos > 1:
        assert N == 5 and pos in (2, 3)
    M = []
    for k in (1, 2):
        D = char(R, b, k)
        w = lambda a: k * (N - pos) - N * a[first]
        assert sum(m * w(a) for a, m in D.items()) == 0
        M.append(
            [
                F(sum(m * w(a) ** r for a, m in D.items()), sum(D.values()))
                for r in (2, 3)
            ]
        )
    (u, v), (p, q) = M
    assert p / u == F(2 * (N + 2), N + 1)
    if N > 2:
        assert q * u != v * p
    else:
        assert not v and not q
    return N, pos


def height_checks():
    singles = []
    extras = []
    pairs = 0
    branches = 0
    private = 0
    for mask in product((0, 1), repeat=8):
        S = support(mask)
        if len(S) < 2 or sum(height(a, S) == 1 for a in roots) <= 8:
            continue
        pairs += 1
        for i in S:
            branches += 1
            I = neighbors[i] - S
            if not I:
                if len(S) == 2:
                    singles.append((code(S), i + 1))
                continue
            (B,) = (B for B in blocks(set(nodes) - (S - {i})) if i in B)
            R = B - I - {i}
            assert layers(B, i)
            k = {}
            for b in I:
                D = sum(char(R, b, 1).values())
                Q = sum(char(R, b, 2).values())
                k[b] = F(4 * Q, D * D)
            assert sum(1 / v for v in k.values()) < 1
            seen = set()
            for H in blocks(R):
                if any(neighbors[j] & (S - {i}) for j in H):
                    continue
                (s,) = (b for b in I if neighbors[b] & H)
                if code(H) == "12345":
                    assert (code(S), i + 1, s + 1) == ("78", 7, 6)
                    # D5 spin, doubled weights. The vector e1 is dual to
                    # the terminal node 1. The vector e1+e2 to node 3.
                    L = sp.Matrix([int(a in neighbors[s]) for a in range(5)])
                    VV = A[:5, :5].inv() * L

                    def raw(a, m, j):
                        return 2 * (m * VV[j] - a[j])

                    vals = []
                    for m in (1, 2):
                        D = char(H, s, m)
                        MM = lambda j, p: sum(
                            a * raw(v, m, j) ** p for v, a in D.items()
                        )
                        vals.append((MM(0, 2), MM(0, 4), (MM(2, 4) - 2 * MM(0, 4)) / 6))
                    assert vals == [(16, 16, 16), (280, 1120, 640)]
                    assert k[s] == F(63, 32) and F(280, 16 * 16) == F(35, 32) > 1
                    private += 1
                    continue
                N, pos = moments(H, s)
                if pos > 1:
                    assert i == 5 and code(S) in ("67", "68", "678")
                assert (s, N) not in seen
                seen.add((s, N))
                private += 1
                r = k[s] * F(N + 2, 2 * (N + 1))
                if len(k) == 1:
                    assert r >= 1
                    continue
                assert 2 * r > k[s]
                D = 1 / r + sum(1 / k[b] for b in I - {s}) - 1
                if D <= 0:
                    continue
                # At each b the pole condition requires this precise ratio.
                bad = []
                for b in I - {s}:
                    ratio = r**2 / (k[b] * (2 * r - k[s]))
                    upper = max(F(inv[b, j]) / F(inv[s, j]) for j in S)
                    if upper < ratio:
                        bad.append((b + 1, ratio, upper))
                assert bad
                extras.append((code(S), i + 1, s + 1, 2 / D, *bad[0]))
    print(
        "mixed",
        pairs,
        "pointed",
        branches,
        "PBW branches",
        layers.cache_info().currsize,
        "private",
        private,
    )
    assert (pairs, branches, private) == (225, 903, 170)
    assert sorted(singles) == [("13", 1), ("24", 2), ("78", 8)]
    assert len(extras) == 12
    for t in sorted(extras):
        print("incompatible heights", *t)


def radial():
    z = sp.Symbol("z")
    for R, b, base, step, first, expected in [
        ("245678", 3, 5, 7, 2, {-2: 15, 5: 6}),
        ("13", 4, 2, 3, 3, {-1: 2, 2: 1}),
        ("123456", 7, 4, 3, 6, {-2: 10, 1: 16, 4: 1}),
    ]:
        vals = Counter()
        for a, m in char(frozenset(int(i) - 1 for i in R), b - 1, 1).items():
            vals[base - step * a[first - 1]] += m
        assert vals == expected
        # An explicit root off the zeros of the character and first derivative.
        pol = [
            sum((z ** ((x - min(vals)) // step)) * x**j * m for x, m in vals.items())
            for j in (0, 1, 2)
        ]
        assert sp.degree(pol[2]) > 0 and pol[2].subs(z, 0)
        assert sp.resultant(pol[2], pol[0] * pol[1], z) != 0


def rational_identities():
    a, c, n, v = sp.symbols("a c n v")
    # Edge condition in v and reciprocal.
    F = (a - n) * (1 + v**2) + (2 * a - (n + 1) * c + n * n + 1) * v
    diff = ((n * v - 1 + c) - a * (v + 1)) * (v * v - 2 * n * v + 1) + (
        2 * a - n + 1 - c
    ) * (v + 1) * (1 - n * v)
    assert sp.expand(diff - (1 - v) * F) == 0
    u = sp.Symbol("u")
    # u = cosh^2(s), x=-exp(2s).
    f1 = sp.S.One
    f3 = 4 * u - 3
    f5 = sp.expand((4 * u - 2) * f3 - f1)
    f7 = sp.expand((4 * u - 2) * f5 - f3)
    assert min(sp.Poly(f7.subs(u, u + sp.Rational(5, 4)), u).all_coeffs()) > 0
    assert f7.subs(u, sp.Rational(5, 4)) == 13
    assert sp.expand(f3 - 3) == 4 * u - 6 and f5 - 5 == 16 * u * u - 20 * u
    # Height identity after the unique possible trace values.
    for N, y, z in [(3, sp.Rational(3, 2), 4), (5, sp.Rational(5, 4), 7)]:
        assert 2 * sp.chebyshevt((N - 1) // 2, 2 * y - 1) == z
        g = (a - N) * z + 2 * a - (N + 1) * c + N * N + 1
        assert sp.expand(2 * g - (N + 1) * (3 * a - 2 * c - (N - 2))) == 0
    # Solve the mass equations after normalization m_s=1.
    k, r, c, H, J, h = sp.symbols("k r c H J h")
    # H=sum_{b!=s} m_b/(r-k_bm_b), J=sum_{b!=s} h_b/(r-k_bm_b)
    mW = (r / (r - k) - c * (H + 1 / (r - k))) / (1 + c * (H + 1 / (r - k)))
    sW = (r - c - c * mW) / (r - k)
    hw = h * sW - c * (1 + mW) * J
    lhs = h * r * (1 + c * (H + 1 / (r - k))) - c * (2 * r - k) * (J + h / (r - k))
    assert sp.cancel(hw - lhs / ((r - k) * (1 + c * (H + 1 / (r - k))))) == 0


if __name__ == "__main__":
    height_checks()
    radial()
    rational_identities()
    print("PASS independent E8 edge audit")
