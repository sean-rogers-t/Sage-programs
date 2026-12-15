"""E8 end support comparison. Run with python -B.

Direct E8 Demazure characters, the E7 alternating sum on its root axis,
analytic coefficient checks and an audit of D7 harmonic generating
functions. No dependency on the earlier stationary slope estimates.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod, comb
import sympy as s

edges = {(0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7)}
A = s.Matrix(8, 8, lambda i, j: 2 * int(i == j) - int((min(i, j), max(i, j)) in edges))
B = A.inv()
assert B.det() == 1
assert tuple(B.row(0)) == (4, 5, 7, 10, 8, 6, 4, 2)
assert tuple(B.row(7)) == (2, 3, 4, 6, 5, 4, 3, 2)
adj = [[j for j in range(8) if A[i, j] < 0] for i in range(8)]


def roots(n):
    todo = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    seen = set(todo)
    for r in todo:
        for i in range(n):
            k = sum(r[j] for j in adj[i] if j < n) - r[i]
            z = r[:i] + (k,) + r[i + 1 :]
            if z not in seen:
                seen.add(z)
                todo.append(z)
    assert len(seen) == {7: 126, 8: 240}[n]
    return [r for r in todo if min(r) >= 0]


def longest():
    z = tuple(map(int, B * s.ones(8, 1)))
    start = z
    word = []
    while True:
        i = next((k for k in range(8) if 2 * z[k] > sum(z[j] for j in adj[k])), None)
        if i is None:
            break
        z = z[:i] + (sum(z[j] for j in adj[i]) - z[i],) + z[i + 1 :]
        word.append(i)
    assert len(word) == 120 and z == tuple(-x for x in start)
    return word


def layers(p, q):
    highest = tuple(map(int, B[:, 0] * p + B[:, 7] * q))
    weights = {highest: 1}
    for i in longest():
        new = defaultdict(int)
        for v, c in weights.items():
            k = v[i]
            m = 2 * k - sum(v[j] for j in adj[i])
            if m >= 0:
                for a in range(k - m, k + 1):
                    new[v[:i] + (a,) + v[i + 1 :]] += c
            elif m < -1:
                for a in range(k + 1, k - m):
                    new[v[:i] + (a,) + v[i + 1 :]] -= c
        weights = {v: c for v, c in new.items() if c}
    dimension = prod(s.Rational(sum(r) + p * r[0] + q * r[7], sum(r)) for r in roots(8))
    assert all(c > 0 for c in weights.values()) and sum(weights.values()) == dimension
    print(
        "Demazure",
        p,
        q,
        "dimension",
        dimension,
        "distinct weights",
        len(weights),
        flush=True,
    )
    mass = Counter()
    angular = Counter()
    for r, c in weights.items():
        if q == 0:
            key = highest[0] - r[0], r[0] - 2 * r[7]
        elif p == 0:
            key = highest[7] - r[7], r[0] - r[7]
        else:
            key = highest[0] - r[0], highest[7] - r[7]
        mass[key] += c
        angular[key] += c * (2 * r[1] - r[3]) ** 2
    assert all(a % 2 == 0 for a in angular.values())
    return mass, Counter({r: c // 2 for r, c in angular.items()})


def initial():
    m, T = layers(1, 1)
    assert m[0, 0] == 1 and T[0, 0] == 0
    assert (m[1, 0], m[0, 1], T[1, 0], T[0, 1]) == (32, 12, 8, 2)
    for p in (1, 2):
        m, T = layers(p, 0)
        assert m[0, 0] == 1 and T[0, 0] == 0
        for j in (-1, 1):
            assert m[1, j] == 32 and T[1, j] == 8
            assert (m[2, 2 * j], T[2, 2 * j]) == ((67, 20) if p == 1 else (529, 272))
        assert (m[2, 0], T[2, 0]) == ((244, 94) if p == 1 else (1036, 514))
    Y = s.symbols("Y")
    P = 32 + 12 * (Y + 1 / Y)
    for q in (1, 2):
        m, T = layers(0, q)
        assert m[0, 0] == 1 and T[0, 0] == 0

        def polynomial(h, b):
            return s.expand(sum(c * Y**k for (j, k), c in h.items() if j == b))

        assert polynomial(m, 1) == s.expand(P)
        assert polynomial(T, 1) == 8 + 2 * (Y + 1 / Y)
        Q = (
            68 + 32 * (Y + 1 / Y) + Y**2 + Y**-2
            if q == 1
            else 1 + (P**2 + P.subs(Y, Y**2)) / 2
        )
        assert polynomial(m, 2) == s.expand(Q)
    print("PASS fixed-plane leading character and moments", flush=True)


def e7_axis():
    roots7 = roots(7)
    C = A[:7, :7]
    data = []
    bands = defaultdict(set)
    for r in roots7:
        row = list(map(int, C * s.Matrix(r)))
        vals = [sum(a * b for a, b in zip(row, z)) for z in roots7]
        signs = (-1) ** sum(k < 0 for k in vals)
        assert signs * (-1) ** (sum(r) - 1) == 1
        perp = [(a[0], sum(a)) for a, k in zip(roots7, vals) if not k]
        assert len(perp) == 30
        bands[r[0]].add(sum(r))
        data.append((r[0], sum(r), perp))
    assert bands == {0: set(range(1, 10)), 1: set(range(1, 17)), 2: {17}}
    assert max(sum(a > 0 for a, b in perp) for k, h, perp in data) == 17

    def terms(d, parity):
        vals = defaultdict(int)
        for k, h, perp in data:
            vals[d * k + h] += (-1) ** (k * parity) * prod(a * d + b for a, b in perp)
        return vals

    for d, cut in ((1, 6), (3, 7), (5, 8), (7, 8)):
        vals = terms(d, 1)
        assert all(
            v > 0 if j <= cut or j == 2 * d + 17 else v < 0 for j, v in vals.items()
        )
    for parity, (a, M) in enumerate(
        (
            (21, [2, 4, 4, 6, 6, 6, 8, 8, 8, 10, 10, 10, 12, 12, 14, 16]),
            (13, [1, 3, 5, 5, 7, 7, 7, 9, 9, 9, 11, 11, 11, 13, 13, 15]),
        )
    ):
        for d in range(19):
            vals = terms(d, parity)
            lhs = sum(k * v for k, v in vals.items())
            assert lhs == 283115520 * (2 * d + a) * prod(d + b for b in M)
    assert all(
        sum((sum(r) + p * r[0]) % 2 == 0 for r in roots7) == 28 for p in range(2)
    )
    print("PASS E7 alternant signs, bands, pin polynomials", flush=True)


def d7_axis():
    t, y, u = s.symbols("t y u")
    f = (1 + t) / (1 - t) ** 11 / (1 - y * t) / (1 - t / y)
    both = (1 - t) ** 2 * f / ((1 - u * t) * (1 - t / u))
    T = 2 * t * f / (1 - t) ** 2

    def D(x, f):
        return x * s.diff(f, x)

    assert s.cancel(D(u, D(u, both)).subs(u, 1) - T) == 0
    assert (
        s.cancel(
            D(y, D(y, f))
            + 12 * (y + 1) / (y - 1) * D(y, f)
            + 66 * T
            - D(t, D(t, f))
            - 12 * D(t, f)
        )
        == 0
    )
    assert s.cancel(f.subs(y, -1) - 1 / ((1 - t) ** 10 * (1 - t**2))) == 0
    assert s.cancel(T.subs(y, -1) - 2 * t / ((1 - t) ** 12 * (1 - t**2))) == 0
    for d in range(1, 12):
        w = [0, 1, 2, 3, 4, 5, d + 6]
        vals = [(-1) ** a * prod((a * a - b * b) for b in w if b != a) for a in w]
        assert min(vals[:-1]) > 0 and ((-1) ** d) * vals[-1] > 0
    print("PASS D7 radial differential identity and reciprocal units", flush=True)


def ordinary_corner():
    x, z, A, a, b = s.symbols("x z A a b")
    u = s.symbols("u")
    # Prescribe beta(v0)=b, gamma(v0)=-a.
    # Confirm the kernel equation and inactive moment identities.
    m, n = s.symbols("m n")
    h = a + b
    X = a / ((h - 1) * m * b)
    Y = -b / ((h - 1) * n * a)
    v0 = s.Matrix([b, -a])
    w = s.Matrix([a, b])
    L = s.Matrix([1, 0])
    R = s.Matrix([0, 1])

    def power(w):
        return w * w.T

    linear = m * X * power(w - L) + n * Y * power(w - R)
    assert (w + linear * v0).applyfunc(s.cancel) == s.zeros(2, 1)
    assert s.cancel(1 - m * X * b + n * Y * a + 1 / (h - 1)) == 0
    assert (
        s.cancel(m * X * (-b) ** 3 + n * Y * a**3 + (a * b * b + b * a * a) / (h - 1))
        == 0
    )
    assert (
        s.cancel(
            (8 * X + 2 * Y).subs({m: 32, n: 12})
            - (3 * a * a - 2 * b * b) / (12 * a * b * (h - 1))
        )
        == 0
    )
    assert (
        s.cancel(
            (-8 * b * X + 2 * a * Y).subs({m: 32, n: 12})
            + (a / s.Integer(4) + b / s.Integer(6)) / (h - 1)
        )
        == 0
    )
    for q20, q11, t20, t11 in ((67, 244, 20, 94), (529, 1036, 272, 514)):
        f = 1 + 32 * (x + z) + q20 * (x * x + z * z) + q11 * x * z
        T = 8 * (x + z) + t20 * (x * x + z * z) + t11 * x * z

        def W(g):
            return A * g - x * s.diff(g, x) - z * s.diff(g, z)

        def V(g):
            return z * s.diff(g, z) - x * s.diff(g, x)

        det = s.expand(W(W(f)) * V(V(f)) - V(W(f)) ** 2)
        e = s.expand(det.subs(z, -x + u * x * x)).coeff(x, 2)
        sol = 128 * (A - 1) ** 2 / A**2 - s.Rational(q20, 4)
        assert s.cancel(e.subs(u, sol)) == 0 and e.coeff(u) == 32 * A**2
        lead = s.cancel(s.expand(T.subs(z, -x + sol * x * x)).coeff(x, 2))
        assert V(T).subs(z, -x).expand().coeff(x, 1) == -16
        if q20 == 67:
            assert lead.subs(A, 4) == 388
        else:
            assert s.cancel(lead - (1024 * (A - 1) ** 2 / A**2 - 1028)) == 0
    print("PASS end octagon and diagonal fold moments", flush=True)


def mixed_real_fold():
    X, Y, w, R, k = s.symbols("X Y w R k")
    P = 32 + 12 * (Y + 1 / Y)
    Q1 = 68 + 32 * (Y + 1 / Y) + Y**2 + Y**-2
    Q2 = 1 + (P**2 + P.subs(Y, Y**2)) / 2

    def dr(f):
        return s.expand(R * f - X * s.diff(f, X))

    def du(f):
        return s.expand(Y * s.diff(f, Y))

    for Q, ratio in ((Q1, s.Rational(8, 3)), (Q2, 32)):
        f = 1 + X * P + X**2 * Q
        A, B = dr(f), du(f)
        a, b, c = dr(A), du(A), du(B)
        assert (a * c - b * b).expand().coeff(X, 1) == s.expand(R**2 * du(du(P)))
        assert (a * B - b * A).expand().coeff(X, 1) == s.expand(R * du(P))
        assert du(c).coeff(X, 1) == du(P)
        assert du(Q).subs(Y, s.I) == ratio * du(P).subs(Y, s.I)
        adj = (R - 1) * P.subs(Y, s.I) / R**2
        new = {X: w + adj * w**2, Y: s.I + k * w}
        assert s.cancel(s.diff(A.subs(new), w).subs(w, 0) - R**2 * adj) == 0
        H = s.cancel(B / X)
        first = s.diff(H.subs(new), w).subs(w, 0) + (1 - R) * adj * H.subs(
            {X: 0, Y: s.I}
        )
        assert (
            s.cancel(first / du(P).subs(Y, s.I) - ratio + 32 * (R - 1) ** 2 / R**2)
            == 0
        )
    print("PASS mixed-real fold and second coefficient", flush=True)


if __name__ == "__main__":
    e7_axis()
    d7_axis()
    ordinary_corner()
    mixed_real_fold()
    initial()
