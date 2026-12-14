"""Independent checks of moving-zero pencils, terminal poles and angular moments.

No imports of primary checkers. Run from borel with
    python -B tools/check_e7_all_pencils_review.py
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import re

import sympy as sp


I = set(range(1, 8))
edges = [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7)]
nb = {i: {j for j in I if (i, j) in edges or (j, i) in edges} for i in I}


def comp(sub):
    sub = set(sub)
    while sub:
        queue = [min(sub)]
        for i in queue:
            queue.extend(nb[i] & sub - set(queue))
        yield set(queue)
        sub -= set(queue)


def path(i, j):
    stack = [(i,)]
    while stack:
        p = stack.pop()
        if p[-1] == j:
            return p
        stack.extend(p + (k,) for k in nb[p[-1]] - set(p))


def name(a):
    return "".join(map(str, sorted(a)))


def supports(roots):
    # Count all edges at the active vertex by grade-one roots.
    for r in range(2, 8):
        for a in combinations(sorted(I), r):
            if sum(sum(g[j - 1] for j in a) == 1 for g in roots) > 7:
                yield set(a)


def diagram():
    C = sp.Matrix([[2 if j == k else -int(k in nb[j]) for k in sorted(I)] for j in sorted(I)])
    inv = C.inv()
    assert (inv[5, 4], inv[5, 5], inv[2, 3], inv[2, 2]) == (5, 4, 8, 6)
    roots = [tuple(int(i == j) for i in sorted(I)) for j in sorted(I)]
    for g in roots:
        for j in sorted(I):
            if 2 * g[j - 1] - sum(g[u - 1] for u in nb[j]) == -1:
                h = tuple(g[u - 1] + int(j == u) for u in sorted(I))
                if h not in roots:
                    roots.append(h)
    assert len(roots) == 63 and len(list(supports(roots))) == 103

    # Cross-check all possible inverted factors against the actual vertex table.
    angles = {}
    table = Path(__file__).resolve().parents[1] / "E7_ALL_VERTEX.md"
    for row in table.read_text(encoding="utf-8").splitlines():
        if not (row.startswith("| \\(P_") or row.startswith("| \\(W\\)")):
            continue
        _, poly, su, _ = row.split("|")
        ff = re.findall(r"P_\{(\d+)\}", poly)
        if "W" in poly:
            ff.append("432")
        for s0 in su.strip().split(", "):
            angles[s0] = ff
    assert len(angles) == 50

    def shape(K, j):
        (u,) = nb[j] & K
        if max(len(nb[w] & K) for w in K) > 2:
            return "spin"
        return ("w" if len(nb[u] & K) == 2 else "t") + str(len(K) + 1)

    seen = Counter()
    counts = Counter()
    for S in supports(roots):
        for i in S:
            paths = {j: path(i, j) for j in S - {i}}
            moving = {a for p in paths.values() for a in p[1:-1]}
            for j in S - {i}:
                priv = [K for K in comp(I - {j}) if not K & S]
                sig = tuple(sorted(shape(K, j) for K in priv))
                prev = [u for u in paths[j][:-1] if u in S]
                if j in moving:
                    assert sig in [(), ("t2",), ("t3",), ("t4",)]
                    if sig and nb[i] <= S and j in nb[i]:
                        shared = [K for K in comp(I - S) if K & nb[j] and K not in priv]
                        if shared:
                            (K,) = shared
                            assert (sig[0], shape(K, j)) in {
                                ("t2", "t2"),
                                ("t2", "t3"),
                                ("t3", "t2"),
                                ("t3", "t3"),
                                ("t4", "t2"),
                            }
                    continue
                factors = {k for h in angles.get(name(S), []) for k in h}
                den = tuple(sorted(shape(K, j) for K in priv if set(name(K)) & factors))
                seen[sig, den] += 1
                if sig != ("t2",):
                    continue
                (K,) = priv
                (l,) = K
                assert nb[l] == {j} and len(nb[j]) == 2
                assert all(g[j - 1] < 2 or g[l - 1] for g in roots)
                p = prev[-1]
                if len(prev) == 1:
                    counts["direct" if j in nb[i] else "retained"] += 1
                    if j in nb[i]:
                        assert (i, j) in {(5, 6), (4, 3)}
                    continue
                if nb[i] <= S and nb[prev[1]] <= S:
                    assert len(nb[i]) == 1
                if p in nb[j]:
                    counts["adjacent"] += 1
                    continue
                r, b = path(p, j)[1], path(p, j)[-2]
                assert r == b or r in nb[b]
                corrected = bool(nb[i] <= S and len(prev) == 2 and nb[p] - S)
                counts["shared", r == b, corrected] += 1
    assert seen == {
        ((), ()): 481,
        (("t2",), ()): 118,
        (("t3",), ()): 18,
        (("t2", "t3"), ("t2",)): 12,
        (("t2", "t4"), ("t2",)): 4,
        (("w5",), ()): 4,
        (("w6",), ()): 1,
        (("t3", "t4"), ("t3", "t4")): 1,
        (("spin",), ()): 1,
    }
    assert counts == {
        "retained": 40,
        "adjacent": 34,
        "direct": 20,
        ("shared", True, False): 12,
        ("shared", True, True): 8,
        ("shared", False, True): 4,
    }
    print("A1 endings", counts)


n, t = sp.symbols("n t")


def h(d, n):
    return sp.prod((n + j) / j for j in range(1, d))


def hook(d, n):
    return sp.prod((n + j) / j for j in range(2, d)) * n * (d - 1)


@lru_cache(None)
def A(power, r=1):
    """Generating series of n**power on arguments r*t."""
    if r != 1:
        return A(power).subs(t, r * t)
    if power == 0:
        return 1 / (1 - t)
    return sp.factor(t * A(power - 1).diff(t))


def gen(poly, r=1):
    return sum(c * A(j, r) for (j,), c in sp.Poly(poly, n).terms())


def der(d, s, blue, k, x=1):
    # GL_d -> GL_{d-1}. For the hook, lower weights (b) or (b,1).
    a, b = sp.symbols("a b")

    def term(poly, start=0):
        return sum(
            c * A(i, x) * (A(j) - (start if j == 0 else 0))
            for (i, j), c in sp.Poly(poly, a, b).terms()
        )

    N = a + b
    v = (d - 1) * a - b
    p = h(d - 1, b)
    if not blue:
        return term(p * h(s, N) * v**k)
    return (
        term(h(s, N + 1) * (x * p * (v + d - 1) ** k + hook(d - 1, b) * (v - 1) ** k), 1)
        + term(hook(s, N - 1) * p * v**k) / t
    )


def cleared(f):
    return sp.together(f).as_numer_denom()[0].expand()


def gfcheck():
    f = n * (n + 1) * (n + 2) * (n + 3)
    g = n * (n - 1) * (n + 1) * (n + 2)
    bs = {
        (3, 1): (2 * n - 7) / 10,
        (3, 2): (n - 2) * (3 * n + 7) / 10,
        (3, 3): (n + 2) * (4 * n**2 + 7 * n - 21) / 20,
        (4, 2): 2 * (n + 4) * (2 * n * n + n - 9) / 15,
    }
    gaps = {
        (3, 0): (n + 1) / 144,
        (3, 1): (n + 4) / 48,
        (4, 0): (n + 1) * (n + 3) / 360,
        (4, 1): (n + 3) * (n + 4) / 90,
    }
    for (d, s), b in bs.items():
        for blue in (0, 1):
            z = der(d, s, blue, 3) - (d - 2) * der(d, s, blue, 2)
            want = (
                f * b
                if blue
                else h(s, n) * sp.prod(n + j for j in range(-1, d + 1)) / {3: 10, 4: 15}[d]
            )
            assert cleared(z - gen(want)) == 0
    for (d, blue), b in gaps.items():
        z = (der(2, d, blue, 2) - der(d, 2, blue, 2) / (d - 1)) / (2 * d)
        assert cleared(z - gen(g * b)) == 0
    rows = {
        (3, 1, 0): (2 * (n + 1) * (n + 3) / 9, 3 * n - 2, 2),
        (3, 1, 1): (
            sp.Rational(1, 9),
            3 * n**3 + 28 * n * n + 27 * n - 10,
            2 * (2 * n + 1) * (2 * n + 5),
        ),
        (3, 2, 0): (2 * (n + 1) ** 2 * (n + 3) / 9, 3 * n - 2, 2),
        (3, 2, 1): ((n + 1) * (n + 2) / 9, 9 * n * n + 45 * n - 10, 6 * n + 10),
        (4, 2, 0): (3 * (n + 1) * (n + 2) * (n + 4) / 64, 8 * n * n - 4 * n - 3, 3),
        (4, 2, 1): (
            sp.Rational(1, 32),
            32 * n**5 + 312 * n**4 + 896 * n**3 + 753 * n**2 - 136 * n - 165,
            3 * (4 * n**3 + 29 * n**2 + 68 * n + 55),
        ),
    }
    for (d, s, blue), (c, F, G) in rows.items():
        y = -sp.Rational(1, d - 1)
        want = gen(c * F) + gen(c * G, y)
        e = cleared(der(d, s, blue, 2, y) - want)
        assert e == 0
        for p in (c, F - G, G):
            q = sp.Poly(sp.sympify(p).subs(n, n + 2 + blue), n)
            assert q.nth(0) > 0 and min(q.all_coeffs()) >= 0


def pivot_trace():
    # Jet of an unstripped character along a constant-f graph,
    # using flat input coordinates and then a tangent basis.
    a, c, b, w, p, q, g, l, s, r = sp.symbols("a c b w p q g l s r")
    u = s - p * r - q * r * r / 2
    f = w + b * (1 + g * r) * u + l * u * u / 2
    M = sp.hessian(sp.exp(-a * s - c * r) * f, (s, r)).subs({s: 0, r: 0})
    P = sp.Matrix([[1, p], [0, 1]])
    M = P.T * M * P
    v = c + a * p
    assert (
        (
            M
            - sp.Matrix(
                [
                    [l - 2 * a * b + a * a * w, b * g - (b - a * w) * v],
                    [b * g - (b - a * w) * v, -b * q + w * v * v],
                ]
            )
        )
        .applyfunc(sp.expand)
        .is_zero_matrix
    )
    H, d = sp.symbols("H d")
    B = b + d * w
    Xtt = q + w * (g * g - H) / b
    vv = g / (1 - a * w / B)
    assert sp.expand((-B * Xtt + w * vv**2 + B * q).diff(w).subs(w, 0) - H) == 0

    # Constrain a varying two-row block and a scalar at the trace pole
    # and use the raw determinant coefficient instead of a trace.
    e, p, q, Q, Q1, Q2, S, c = sp.symbols("e p q Q Q1 Q2 S c")
    P, P1, P2 = sp.symbols("P P1 P2")
    h = P - P1**2 / P2
    D = sp.Matrix([[P / h, P1 / h, 0], [P1 / h, P2 / h, 0], [0, 0, -1 / a**2]])
    M = sp.Matrix([[e * e * Q * S, e * Q1 * S, 0], [e * Q1 * S, Q2 * S, 0], [0, 0, c]])
    R = sp.Matrix([[1, 0], [0, 1], [-a, 0]])
    z = sp.symbols("z")
    K = (R.T * (z * D - M) * R).det()
    assert K.diff(z, 2) == 0
    r = P1 / P2
    assert (
        cleared(-K.diff(z) * h / P2 - a * a * c - S * (e * e * Q - 2 * e * r * Q1 + r * r * Q2))
        == 0
    )
    # r=t+O(t^2), h=1-p*t^2/2+O(t^3) at the angular identity.
    s = (1 + e * p * t * t / 2) * (e * e * (1 + q * t * t / 2) - 2 * e * t * t * q + t * t * q)
    coeff = s.expand().coeff(t, 2)
    assert sp.expand(coeff - ((e * e / 2 - 2 * e + 1) * q + e**3 * p / 2)) == 0

    # Direct normalized second moments from GL interlacing of rectangles.
    def moment(d, k, e):
        total = wt = 0
        for j in range(e + 1):
            mu = [e] * (k - 1) + [j] + [0] * (d - 1 - k)
            dim = sp.prod(
                1 + sp.Rational(mu[u] - mu[v], v - u) for u, v in combinations(range(d - 1), 2)
            )
            total += dim
            wt += dim * (d * (e - j) - e * k) ** 2
        return sp.Rational(wt, total)

    for d, k in [(2, 1), (3, 1), (4, 1), (5, 2)]:
        for a in (2, 3):
            beta = moment(d, k, 1)
            gamma = moment(d, k, a)
            assert gamma * (1 + d) == beta * a * (a + d)
            assert coeff.subs({p: beta, q: gamma, e: a}) > 0

    # At a two-block coincidence the perturbation is a height square.
    u, v, y, D = sp.symbols("u v y D")
    H = sp.Matrix([[z - D, 0], [0, z]]) - y * sp.Matrix([u, v]) * sp.Matrix([[u, v]])
    disc = sp.discriminant(H.det(), z)
    assert sp.discriminant(disc, D) == -16 * u * u * v * v * y * y


def a1_jets():
    u, v = sp.symbols("u v")
    f = 1 / ((1 - t * u) * (1 - t * v))
    sums = [0, n + 1, n * (n + 2), (n + 1) * ((n + 1) ** 2 - 3)]
    for k in (1, 2, 3):
        f = u * f.diff(u) - v * f.diff(v)
        z = f.subs({u: 1, v: -1})
        want = (gen(sums[k]) + (-1) ** k * gen(sums[k], -1)) / 2
        assert cleared(z - want) == 0
    # Numerator and denominator jets along a*D_minus + eps*L*D_plus.
    a, C, Cp, E, L, g, H = sp.symbols("a C Cp E L g H")
    m = n
    R = C * sums[3] / (2 * L)
    N1 = 2 * a * L * C * m * sums[1] + a * a * (
        Cp * sums[2].subs(n, m - 1) - E * sums[2].subs(n, m + 1)
    )
    f = L * (u + v)
    h = g * (u * u + v * v) + H * u * v

    def dm(f):
        return u * f.diff(u) - v * f.diff(v)

    D1 = (a * a * dm(dm(h)) + 2 * a * L * dm(f)).subs({u: 1, v: -1})
    lhs = (Cp - (m + 3) * E / (m - 1)) / (C * L)
    rhs = 4 * g / L**2 * ((m + 1) ** 2 - 3) / (m - 1) + 2 * (m + 2) / a
    assert cleared((N1 - R * D1) / (a * a * C * L * (m * m - 1)) - lhs + rhs) == 0
    # o=3 and m>=5. Even at a=(m-1)/3 the right side is negative.
    assert all(
        c > 0
        for c in sp.Poly((2 * ((m + 1) ** 2 - 3) - 6 * (m + 2)).subs(m, n + 5), n).all_coeffs()
    )


if __name__ == "__main__":
    diagram()
    pivot_trace()
    a1_jets()
    gfcheck()
    print("PASS. Pivots, constrained trace, terminal jets, cubic gaps and radial poles.")
