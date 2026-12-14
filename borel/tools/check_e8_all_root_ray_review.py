"""Independent E8 root-ray controls, with no project root/character modules.

Run from borel: python -B tools/check_e8_all_root_ray_review.py
All identities over QQ. The stationary exclusions for arbitrary labels are in
E8_ALL_ROOT_RAY_REVIEW.md. The samples do not replace those arguments.
"""

from collections import Counter
from itertools import combinations, product

import sympy as s


def roots():
    # Double coordinates in a Euclidean orthonormal frame.
    R = set()
    for i, j in combinations(range(8), 2):
        for u, v in product((-2, 2), repeat=2):
            w = [0] * 8
            w[i], w[j] = u, v
            R.add(tuple(w))
    R.update(w for w in product((-1, 1), repeat=8) if sum(w) % 4 == 0)
    assert len(R) == 240
    return R


def e7_layer_point(R):
    # theta=(1,...,1)/2. Log directions e_i-e_8, i=1,...,7.
    a = s.Symbol("a")

    def coords(r):
        return tuple((c - r[-1]) // 2 for c in r[:7])

    E = [coords(r) for r in R if sum(r) == 0]
    G = [coords(r) for r in R if sum(r) == 4]
    assert len(E) == 126 and len(G) == 56
    assert set(G) == {
        tuple(u * (int(i in pair) - int(7 in pair)) for i in range(7))
        for u in (-1, 1)
        for pair in combinations(range(8), 2)
    }
    U = a**2 + a**-2
    V = a**2 - a**-2
    T = 3 * a**8 - 2 * a**4 + 3

    def D(f):
        return s.expand(a * s.diff(f, a))

    def eq(f, g=0):
        assert s.expand(f - g) == 0, (f, g)

    def on_test(f, g=0):
        num, den = s.cancel(f - g).as_numer_denom()
        assert s.rem(num, T, a) == 0 and s.gcd(den, T) == 1

    def unit(f):
        num, den = s.cancel(f).as_numer_denom()
        assert s.gcd(num * den, T) == 1

    eq(T, a**4 * (3 * U**2 - 8))
    unit(a * U * V)
    P = sum(a ** sum(w) for w in G)
    adj = 7 + sum(a ** sum(w) for w in E)
    H = [
        [sum(w[i] * w[j] * a ** sum(w) for w in G) for j in range(7)] for i in range(7)
    ]
    # Axial and perpendicular channels are exact eigenchannels by this check.
    assert all(H[i][j] == H[0][int(i != j)] for i in range(7) for j in range(7))
    A = H[0][0] + 6 * H[0][1]
    B = H[0][0] - H[0][1]
    eq(7 * A, D(D(P)))
    eq(7 * A, 84 * U * (3 * U**2 - 8))
    eq(B, U * (U**2 + 2))
    on_test(A)
    for f in (D(P), B, D(A), D(B)):
        unit(f)
    eq(P, 7 * U**3)
    eq(adj, 7 * (U**4 + U**2 - 1))
    unit(P)
    Dpair = D((P**2 + P.subs(a, a**2)) / 2 + 1)
    on_test(Dpair / (P * D(P)), s.Rational(113, 112))
    on_test(D(adj + 1) / (P * D(P)), s.Rational(19, 224))
    print("Independent A7 point: Hessian rank 6, normal derivative rank 7,")
    print("  D_v B2/(P D_v P) = 19/224 or 113/112.")


def simplex_limits(R):
    # A simplex facet with doubled coordinates of eight half-roots,
    # and the D7 facet at e8. Compute both as maximizers, never using a
    # simple-root Cartan matrix. (A simplex normal has one odd sign.)
    normal = (1,) * 7 + (-1,)

    def face(z):
        vals = {r: sum(a * b for a, b in zip(r, z)) for r in R}
        return sorted(r for r in R if vals[r] == max(vals.values()))

    A = face(normal)
    D = face((0,) * 7 + (1,))
    assert len(A) == 8 and len(D) == 14
    assert s.Matrix(A) * s.Matrix(A).T == 4 * (s.eye(8) + s.ones(8))
    assert all(w[7] == 2 and sum(x != 0 for x in w[:7]) == 1 for w in D)
    # Cover all simplex sizes and inner products without choosing a chart.
    for k in range(2, 9):
        for r in product((-1, 0, 1), repeat=k):
            if (
                len(set(r)) == k
                and (k + 1) * (sum(x * x for x in r) - 2) == sum(r) ** 2
            ):
                assert sum(r) == 0
    assert Counter((abs(w[7]), sum(c != 0 for c in w[:7])) for w in R) == {
        (0, 2): 84,
        (1, 7): 128,
        (2, 1): 28,
    }
    print("Euclidean D7 and simplex vertices and projected root types verified.")


def radial_series():
    # Riccati comparison and pairwise drift in arbitrary D_n.
    z, x, y, U, V, n = s.symbols("z x y U V n")
    b = z + 1 / z
    d = 1 / z - z
    u, v = 1 / (b - x), 1 / (b - y)

    def eq(f, g):
        assert s.cancel(f - g) == 0

    eq(2 * (x * x - 4) * u**2 + x * u, 2 * d**2 * u**2 - 3 * b * u + 1)
    eq(((x * x - 4) * u - (y * y - 4) * v) / (x - y), d**2 * u * v - 1)
    Elog = 1 - n - b / d + d * U
    E2log = z * s.diff(Elog, z) + s.diff(Elog, U) * d * V
    eq(
        E2log + Elog**2 + 2 * (n - 1) * Elog,
        d**2 * (V + U**2) - 3 * b * U + n * (2 - n),
    )
    # Weighted pin identity, all-free and all-free pair ratio.
    m, r, t, w = s.symbols("m r t w")
    eq((t - 1 / t) / (t + 1 / t - 2), (t + 1) / (t - 1))
    eq((t - 1 / t) / (t + 1 / t + 2), (t - 1) / (t + 1))
    eq(
        (r * (t + 1) / (t - 1) + (6 - r) * (t - 1) / (t + 1) - 6) * (t * t - 1),
        2 * ((2 * r - 6) * t + 6),
    )
    eq(
        (w - 1 / w - t + 1 / t) / (t + 1 / t - w - 1 / w) - m,
        ((m - 1) - (1 + m) * t * w) / (t * w - 1),
    )
    print("Generating-function radial equation for D_n and pin identities verified.")


if __name__ == "__main__":
    R = roots()
    e7_layer_point(R)
    simplex_limits(R)
    radial_series()
