"""E7 packet signs, including arbitrary positive target rescalings.

Root and minuscule orbits, lattice witnesses, moments, ascending folds,
stationary slopes, and checks on the earlier polygon comparison.
Run python -B tools/check_e7_all_signs_review.py.
"""

from math import comb
import sympy as sp
from collections import Counter
from itertools import product
from check_e7_all_minimum_review import A, orbit

nodes = tuple(range(7))
B = A.inv()
I = sp.eye(7)
J = (1, 2, 3, 4, 6)


def weights(k):
    for x in orbit(A, k):
        yield B[:, k] - sp.Matrix(x)


roots = list(weights(0))
small = list(weights(6))
e1 = B[:, 0] / 2
e2 = (B[:, 5] - B[:, 0]) / 2
delta = 2 * e2


def pair(a, b):
    return (a.T * A * b)[0]


def project(v):
    return int(v[0]), int(v[5] - v[0])


def reflection(x):
    return I - x * (x.T * A)


def unit(i):
    return I[:, i]


D4 = sp.Matrix([[1, -1, 0, 0], [0, 0, 1, -1], [0, 1, -1, 0], [0, 0, 1, 1]])
# Rows indexed 3,2,4,5 in one-based notation.
trial = I[:, [2, 1, 3, 4]] * D4.inv().T


def lattice():
    assert delta in roots and all(pair(delta, unit(i)) == 0 for i in J)
    assert pair(e1, e1) == pair(e2, e2) == sp.Rational(1, 2) and pair(e1, e2) == 0
    assert trial.T * A * trial == sp.eye(4)
    w = reflection(delta)
    R = I[:, list(J)]
    odd0 = B[:, 1] - B[:, 2]
    odd1 = B[:, 2] - B[:, 6]
    assert pair(odd0, delta) == pair(odd1, delta) == 0
    assert all(any(not c.is_integer for c in x) for x in [odd0, odd1])
    assert pair(odd0, unit(6)) == 0
    assert pair(odd1, trial[:, 0]) == 1
    T = [reflection(unit(6))]
    for j in range(1, 4):
        u = trial[:, 0] - trial[:, j]
        v = trial[:, 0] + trial[:, j]
        assert u in roots and v in roots
        g = reflection(u) * reflection(v)
        T.append(g)
        y = (
            reflection(trial[:, 0] - trial[:, next(i for i in range(1, 4) if i != j)])
            * odd1
        )
        assert g * y == w * y == y and any(not c.is_integer for c in y)
    assert all(g * h == h * g for g in T for h in T + [w])
    group = [I]
    for g in T:
        group += [h * g for h in group]
        image = (I - g) * B
        assert image == image.applyfunc(int)
        assert image[0, :].is_zero_matrix and image[5, :].is_zero_matrix
    # Every retained simple root is itself a difference of E7 roots.
    diffs = {tuple((I - g) * x) for x in roots for g in group}
    assert all(tuple(R[:, i]) in diffs for i in range(len(J)))
    assert all(
        project(w * unit(j)) == (project(unit(j))[0], -project(unit(j))[1])
        for j in nodes
    )
    print("S differences, odd witnesses, angular reflection", tuple(delta))


def coefficient(W, h):
    return Counter(project(x)[1] for x in W if x[0] == h)


def powers(W, h, i):
    D = Counter()
    for x in W:
        if x[0] == h:
            D[project(x)[1]] += pair(unit(i), x) ** 2
    return {int(k): int(v) for k, v in D.items() if v}


def grades():
    assert coefficient(roots, 2) == {0: 1}
    assert coefficient(roots, 1) == {0: 16, 1: 8, -1: 8}
    assert coefficient(roots, 0) == {0: 26, 1: 16, -1: 16, 2: 1, -2: 1}
    assert coefficient(small, 1) == {0: 8, 1: 2, -1: 2}
    assert coefficient(small, 0) == {0: 16, 1: 8, -1: 8}
    assert max(x[0] for x in small) == 1
    assert all(powers(roots, 1, j) == {-1: 4, 0: 8, 1: 4} for j in J[:-1])
    assert powers(roots, 1, 6) == {0: 16}
    assert all(powers(small, 1, j) == {0: 4} for j in J[:-1])
    assert powers(small, 1, 6) == {-1: 2, 1: 2}
    print("angular layers and transverse moments from both orbits")


def fold_checks():
    X, Y, r, w = sp.symbols("X Y r w")
    P = 16 + 8 * (Y + 1 / Y)
    direct = 33 + 16 * (Y + 1 / Y) + Y**2 + Y**-2
    large = 1 + (P**2 + P.subs(Y, Y**2)) / 2
    dy = lambda f: sp.expand(Y * sp.diff(f, Y))
    H = 8 + 2 * (Y + 1 / Y)
    assert sp.expand(H * dy(dy(H)) - dy(H) ** 2) == 16 * (Y + 1 + 1 / Y)
    assert (
        sp.rem(
            sp.cancel((dy(H) / H) ** 2 + sp.Rational(1, 3)).as_numer_denom()[0],
            Y**2 + Y + 1,
            Y,
        )
        == 0
    )
    assert dy(P) == 4 * dy(H)
    for Q, ratio in ((direct, 2), (large, 16)):
        f = 1 + X * P + X**2 * Q
        dx = lambda h: sp.expand(r * h - X * sp.diff(h, X))
        A, B = dx(f), dy(f)
        a, b, c = dx(A), dy(A), dy(B)
        assert sp.expand(a * c - b**2).coeff(X, 1) == sp.expand(r**2 * dy(dy(P)))
        assert sp.expand(a * B - b * A).coeff(X, 1) == sp.expand(r * dy(P))
        assert sp.expand(dy(c)).coeff(X, 1) == dy(P)
        assert dy(Q).subs(Y, sp.I) == ratio * dy(P).subs(Y, sp.I)
        k = sp.symbols("k")
        # Formal second coefficient at a fixed first output with arbitrary
        # angular displacement k*w. Use w^r F1=r, w^(r-1) F2 as units.
        Y0 = sp.I
        d = (r - 1) * P.subs(Y, Y0) / r**2
        varying = {X: w + d * w**2, Y: Y0 + k * w}
        # Work directly with first derivatives, avoiding formal powers r.
        dg = sp.diff(A.subs(varying), w).subs(w, 0) - r**2 * d
        assert sp.cancel(dg) == 0
        L = sp.cancel(B / X)
        dh = sp.diff(L.subs(varying), w).subs(w, 0) + (1 - r) * d * L.subs(
            {Y: Y0, X: 0}
        )
        assert (
            sp.cancel(dh / dy(P).subs(Y, Y0) - ratio + 16 * (r - 1) ** 2 / r**2) == 0
        )
    print("determinant, normal pairing and reflected coefficient separation")


def eliminated_paths():
    """Check all support cases without substituting labels for growth."""
    N = {i: {j for j in nodes if A[i, j] < 0} for i in nodes}

    def spread(V, S):
        T = V & S
        for _ in nodes:
            T |= V & set().union(*(N[i] for i in T))
        return T

    rows = Counter()
    G = 2 * B
    for d in product((0, 1), repeat=7):
        S = {i for i, t in enumerate(d) if t}
        if not S:
            continue
        a, b = G[0, :].dot(d), G[5, :].dot(d)
        if b == a:
            assert S == {0}
            rows["last ray"] += 1
            continue
        if b == 2 * a:
            assert S <= {5, 6}
            rows["square"] += 1
            continue
        assert a < b < 2 * a
        rows["octagon"] += 1
        for i in (0, 5):
            assert i in spread(set(J) | {i}, S)
        for V in (set(J[:-1]), {6}):
            if not V & S:
                continue
            for j in V:
                U = V - {j}
                if spread(U, S) != U:
                    continue
                h, l = [int(i not in spread((set(J) - {j}) | {i}, S)) for i in (0, 5)]
                y = [int(G[j, t] - h * G[0, t] - l * G[5, t]) for t in S]
                if j == 6 and l:
                    assert S == {0, 6} and max(y) <= 0 and min(y) < 0
                    rows["decay"] += 1
                else:
                    assert min(y) >= 0 and max(y) > 0
                    rows["growth"] += 1
    assert rows["octagon"] == 123 and rows["square"] == 3 and rows["last ray"] == 1
    assert rows["decay"] == 1
    print("elimination paths", dict(rows))


def square_layers():
    """Direct full Demazure characters for six interpolation points."""
    from check_e7_all_path_review import angular

    n, m = sp.symbols("n m")
    for a in range(3):
        M, N, T2, T11 = (
            (8 * n, 37 * n - 35, 40 * (n - 1), 68 * n - 60),
            (16 * (n + 1), 102 * n + 32, 104 * n + 24, 200 * n + 80),
            (16 * (n + 1), 137 * (n + 1), 144 * (n + 1), 260 * (n + 1)),
        )[a]
        for b in (1, 2) if a == 0 else (0, 1):
            D = angular(frozenset(nodes), (0,) * 5 + (a, b))
            levels = Counter()
            for x, weight in D.items():
                if not 1 <= x[5] <= 2:
                    continue
                i, j = x[0], x[5] - x[0]
                assert min(i, j) >= 0
                levels[i, j, "mass"] += weight
                levels[i, j, "D4"] += weight * (x[3] - 2 * x[1]) ** 2
                levels[i, j, "A1"] += weight * (b + x[5] - 2 * x[6]) ** 2
            assert all(levels[i, j, k] == levels[j, i, k] for i, j, k in list(levels))
            assert levels[1, 0, "mass"] == M.subs(n, b)
            assert levels[2, 0, "mass"] == N.subs(n, b)
            assert 2 * levels[1, 0, "D4"] == M.subs(n, b)
            assert levels[2, 0, "D4"] == T2.subs(n, b)
            assert levels[1, 1, "D4"] == T11.subs(n, b)
            if not b:
                assert (levels[1, 0, "A1"], levels[2, 0, "A1"], levels[1, 1, "A1"]) == (
                    (16, 8, 64) if a == 1 else (16, 288, 512)
                )
            angular.cache_clear()
        h = n + 2 * (m if a == 2 else a)
        k = sp.solve(
            (2 * M * sp.Symbol("k") + 8 * N) * h**2 * (n + 1)
            - M**2 * (2 * h - 1) ** 2,
            sp.Symbol("k"),
        )[0]
        t = sp.factor(M * k + 2 * T2 - T11)
        exp = (
            -8 * (n - 1) * (n + 19) / (n + 1),
            16 * (7 * n**3 + 18 * n**2 + 28 * n + 32) / (n + 2) ** 2,
            -8 * (n + 1) * (h**2 + 64 * h - 16) / h**2,
        )[a]
        assert sp.cancel(t - exp) == 0
        if a:
            val = 32 * k.subs(n, 0) + (-48 if a == 1 else 64)
            assert sp.cancel(val - (272 if a == 1 else -8 - 512 / m + 64 / m**2)) == 0
    print("D4 and A1 at square corners via six full Demazure modules")


def pin_checks():
    X, u, h, L, Z = sp.symbols("X u h L Z")
    # The quarter-order ambiguity at D6 pin multiplicity six.
    p = u**6 + h * X * u**2
    at = lambda j: sp.diff(p, u, j).subs(X, u**4)
    assert at(1).subs(h, sp.solve(at(2), h)[0]) == -24 * u**5
    # Resonances for a D5 double zero and the perturbed octuple zero.
    a = L - h
    for d in (2, 8):
        det = L**2 * d * (d - 1) - (L * d) ** 2
        assert sp.expand(det) == -d * L**2
    det = (L**2 * Z + a**2) * 56 * Z - (8 * L * Z + a) ** 2
    assert sp.expand(det.subs(Z, -sp.Rational(1, 8)) + (7 * L - 8 * h) ** 2 / 8) == 0
    assert (
        sp.expand((L**2 * Z + a**2).subs(Z, -a / (8 * L)) - a * (7 * L - 8 * h) / 8)
        == 0
    )
    print("two pin cancellations and the perturbed octuple zero")


w = sp.symbols("w")


def slopes(d):
    b2, b = 0, 1
    for i in range(1, d + 1):
        # coefficient of (1+t)/(1-t)^7
        b2, b = b, (comb(i + 6, 6) + comb(i + 5, 6) - (2 + w) * b - b2).expand()
    bp = sp.diff(b, w)
    c = ((w + 2) * bp * b + w * (w + 4) * (sp.diff(bp, w) * b - bp**2)).expand()
    return b, bp, c


def bounds(poly, lo, hi):
    p = q = 0
    for a in sp.Poly(poly, w).all_coeffs():
        p, q = min(p * lo, p * hi) + a, max(q * lo, q * hi) + a
    return p, q


def station():
    for d in range(1, 16):
        b, bp, c = slopes(d)
        roots = sp.Poly(c, w).intervals(eps=sp.Rational(1, 10**10), inf=0)
        z = sp.Poly(b, w).intervals(inf=0)
        assert len(z) == d % 2 and all(m == 1 for _, m in z)
        assert len(roots) == 2 * (1 - d % 2)
        kinds = []
        for (a, h), m in roots:
            assert m == 1 and a > 0
            x, y = bounds(b, a, h)
            p, q = bounds(bp, a, h)
            assert x > 0 and p * q > 0
            r = a * (a + 4) * min(p * p, q * q) / y**2
            s = h * (h + 4) * max(p * p, q * q) / x**2
            if p < 0:
                assert 0 < r <= s < sp.Rational(1, 4)
                kinds.append(-1)
            else:
                assert d * d < r <= s < (d + 4) ** 2
                kinds.append(1)
        assert sorted(kinds) == ([-1, 1] if d % 2 == 0 else [])
    print("D5 stationary slopes, d=1 through 15")


def large_slope_numbers():
    """Upper bounds from n>=20, p<=1/2. Rational checks at the endpoints."""
    Q = sp.Rational
    n = 20
    r1 = Q(15, n * n - 4)
    r2 = Q(3, n * n - 1)
    r3 = Q(3, 2 * n * n * (n * n - 1))
    # |D^j E|/p, j<=3, in the Taylor remainder estimate.
    top = r1 * (1 + 8 * r2 + 27 * r3)
    assert top < Q(41, 1000)
    t = top / (1 - top / 2)
    assert t + 3 * t * t / 2 + 2 * t**3 / 4 < Q(5, 100)
    assert (1 - top / 2) * 64 * n * (1 - Q(1, n * n)) * (1 - Q(4, n * n)) / 360 > 1
    assert n**6 * Q(16, 3) ** 3 / 360 < 3 ** n and (1 + Q(1, n)) ** 6 < 3
    assert 8 * n * n < n**5
    assert Q(56, n**3) < Q(97 * 49, 10000)
    gap = Q(99, 100) * n - 4
    q = Q(17, 1000)
    assert q * (1 - q) * gap**2 > 2
    assert (Q(11, 10) + 4 * q / (1 - q)) * n / (2 * gap) < Q(8, 10)
    assert 4 + Q(11, 10) * q / (1 - q) < Q(41, 10)
    assert Q(41, 10) / gap < Q(27, 100)
    assert (1 - q) * (1 - 2 * q) * 3 * gap > 40
    print("D5 large-index rational estimates")


if __name__ == "__main__":
    lattice()
    grades()
    fold_checks()
    eliminated_paths()
    pin_checks()
    station()
    large_slope_numbers()
    square_layers()
    print("PASS independent packet signs checks")
