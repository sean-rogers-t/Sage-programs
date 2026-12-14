"""Independent Euclidean, A2^3 and local checks for E8_ALL_3875_REVIEW.md."""

import sympy as sp
from itertools import combinations, permutations, product
from collections import Counter


def e8():
    # Doubled vectors in an orthonormal frame. The E8 lattice imposes sum=0 mod 4.
    shell = set()
    for i, u in product(range(8), (-4, 4)):
        shell.add(tuple(u * int(j == i) for j in range(8)))
    for I in combinations(range(8), 4):
        for a in product((-2, 2), repeat=4):
            d = dict(zip(I, a))
            shell.add(tuple(d.get(i, 0) for i in range(8)))
    for i in range(8):
        for a in product((-1, 1), repeat=8):
            b = tuple(t * (3 if j == i else 1) for j, t in enumerate(a))
            if sum(b) % 4 == 0:
                shell.add(b)
    assert len(shell) == 2160

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y)) // 4

    U = [tuple(2 * int(j in (i, 7)) for j in range(8)) for i in (6, 5, 4)]
    D = [w for w in shell if dot(w, (1,) * 7 + (5,)) == 5]
    assert len(D) == 8 and abs(sp.Matrix(D).det()) == 5 * 2**8
    for j, (d, k) in enumerate(((7, 126), (6, 27), (5, 10)), 1):
        F = [w for w in shell if all(dot(w, n) == 2 for n in U[:j])]
        assert len(F) == k
        B = sp.Matrix(F) / 2
        assert B.rank() == d + 1
        if j > 1:
            assert {dot(x, y) for x, y in product(F, repeat=2)} == {2, 3, 4}
            centered = B - sp.ones(k, 1) * (sp.ones(1, k) * B / k)
            M = centered.T * centered
            expected = 6 if d == 6 else 2
            assert M.rank() == d and M * M == expected * M
            tangent = [w for w in shell if all(dot(w, n) == 0 for n in U[:j])]
            assert len(tangent) == (270 if d == 6 else 90)
            for w in tangent:
                assert sum(dot(x, w) ** 2 for x in F) == 4 * expected < k
    print("All 2160 norm-four vectors, simplex and the two-distance moments pass.")


def a2_root_model():
    # Tripled Euclidean vectors in three trace-free triples.
    E = tuple(tuple(3 * int(i == j) - 1 for j in range(3)) for i in range(3))
    roots = set()
    for i in range(3):
        for x, y in permutations(E, 2):
            roots.add(
                (0,) * (3 * i) + tuple(a - b for a, b in zip(x, y)) + (0,) * (6 - 3 * i)
            )
    for p in product(E, repeat=3):
        v = sum(p, ())
        roots.update((v, tuple(-x for x in v)))
    W = set()
    for i in range(3):
        for x, y in product(E, repeat=2):
            p = [(0,) * 3] * 3
            p[i] = x
            p[(i + 1) % 3] = tuple(-z for z in y)
            W.add(sum(p, ()))
    assert len(roots) == 72 and sp.Matrix(list(roots)).rank() == 6 and len(W) == 27

    def refl(x, r):
        p = sum(a * b for a, b in zip(x, r))
        assert p % 9 == 0
        return tuple(a - (p // 9) * b for a, b in zip(x, r))

    for r in roots:
        assert sum(a * a for a in r) == 18 and {refl(x, r) for x in roots} == roots
    orb = [min(W)]
    for x in orb:
        for r in roots:
            v = refl(x, r)
            if v not in orb:
                orb.append(v)
    assert set(orb) == W and all(sum(a * a for a in x) == 12 for x in W)
    print("A2^3 vectors realize 72 roots and one orbit of 27 weights.")


def triple_points():
    # GF(19) contains mu_9. The note classifies the exact lifts in characteristic zero.
    p = 19
    mu3 = [t for t in range(1, p) if pow(t, 3, p) == 1]
    mu9 = [t for t in range(1, p) if pow(t, 9, p) == 1]

    def inv(x):
        return pow(x, -1, p)

    def repeat(x):
        return set(permutations((x, x, inv(x * x))))

    points = set(product(permutations(mu3), repeat=3))
    assert len(points) == 216
    for u, v, w in product(mu3, repeat=3):
        if u * v * w % p != 1:
            points.add(((u,) * 3, (v,) * 3, (w,) * 3))
    assert len(points) == 234
    for u, v, w in product(mu9, repeat=3):
        h = u**3 % p
        if h == 1 or v**3 % p != h or w**3 % p != h or u * v * w % p != h * h % p:
            continue
        points.update(product(repeat(u), repeat(v), repeat(w)))
    assert len(points) == 720
    E = ((1, 0), (0, 1), (-1, -1))
    W = []
    for i, j, k in product(range(3), repeat=3):
        z = [0] * 6
        for b in (0, 1):
            z[2 * i + b] = E[j][b]
            z[2 * ((i + 1) % 3) + b] = -E[k][b]
        W.append((i, j, k, z))
    dets = Counter()
    for T in points:
        s = 0
        Y = [0] * 6
        H = [[0] * 6 for i in range(6)]
        for i, j, k, z in W:
            a = T[i][j] * inv(T[(i + 1) % 3][k])
            s += a
            for r in range(6):
                if z[r]:
                    Y[r] += a * z[r]
                    for c in range(6):
                        H[r][c] += a * z[r] * z[c]
        assert s % p == 0 and all(a % p == 0 for a in Y)
        assert all(sp.prod(v) % p == 1 for v in T)
        X = [sum(v) % p for v in T]
        Z = [sum(map(inv, v)) % p for v in T]
        assert (sum(a * b for a, b in zip(X, Z)) + sp.prod(X) + sp.prod(Z)) % p == 0
        d = int(sp.Matrix(H).det()) % p
        assert d != 0
        dets[d] += 1
    print("720 separate lifted E6 points: Q=-2 and Hessian residues", dict(dets))


def mixed_impossibilities():
    p = sp.Symbol("p")
    assert (
        sp.expand(p**2 * (3 + 2 * p) - (2 + 3 * p) - (p - 1) * (p + 2) * (2 * p + 1))
        == 0
    )
    for m, z in [
        (1, 9),
        (sp.Rational(-1, 2), sp.Rational(-9, 2)),
        (-2, sp.Rational(9, 4)),
    ]:
        m = sp.Rational(m)
        U = -m / (3 + 2 * m)
        V = -2 - 3 * m
        assert 9 * m / V + 3 * (2 + 1 / V) + 3 * (2 + U) / m == z
    assert sp.gcd(4 * (1 + p) ** 2 - p, p**3 - 1) == 1
    print("Mixed and order-three Moebius exclusions pass.")


def spin_point():
    # z_1=1. Other letters have common ratio x=(z-z^-1)/(z+z^-1).
    x = sp.Symbol("x")
    q = 1 + 6 * sum(x ** (2 * j) for j in range(1, 5))
    g = 6 * x * (1 - x**10)
    b = 5 * x**4 * (1 - x**2)
    c = 2 * x + 4 * x**3 - 6 * x**9
    assert sp.expand(1 + 5 * x**2 - 6 * x**10 - (1 - x * x) * q) == 0
    for y in (
        x * x - 1,
        g,
        g - c,
        g * (g + 5 * c) - 6 * b * b,
        36 * x**10 * g - 72 * x**5 * b + 6 * (g + 5 * c),
    ):
        assert sp.gcd(y, q) == 1
    # Derive all three contractions from the 64 signs before imposing q.
    z = sp.Symbol("z")
    R = [w for w in product((-1, 1), repeat=7) if sp.prod(w) == 1]
    t = (z - z**-1) / (z + z**-1)
    N = (z + 1 / z) ** 6

    def E(i, j, third):
        return sum(
            z ** sum(w[1:])
            * w[i]
            * w[j]
            * (sum(w[1:]) - 6 * t**5 * w[0] if third else 1)
            for w in R
        )

    for i, j, a, d in [(0, 0, 1, g), (0, 1, x**5, b), (1, 1, 1, g), (1, 2, x * x, c)]:
        for third, value in [(False, a), (True, d)]:
            assert sp.cancel(E(i, j, third) / N - sp.sympify(value).subs(x, t)) == 0
    print(
        "Distinct 1+6 half-spin witness: Hessian rank six and normal derivative invertible."
    )


def intersection():
    s, t, A, B = sp.symbols("s t A B")
    a, b = sp.Matrix([1, 2]), sp.Matrix([2, 1])
    assert (s * A * a * a.T + t * B * b * b.T).det() == 9 * s * t * A * B
    R = 240 * 56 * 80 // 2
    n2 = 240 * (21312 - 56 * 80)
    n5 = 17280
    N = 2 * n2 + 3 * R + 5 * n5
    degree = 8 * N + 6 * R
    canonical = 7 * N + 5 * R - n2 - n5
    assert canonical == degree - 2 * N + n2 + 2 * R + 4 * n5
    assert (N, degree, canonical) == (9778560, 81454080, 67080960)
    print("Blowup degree and adjunction", N, degree, canonical // 2 + 1)


if __name__ == "__main__":
    e8()
    a2_root_model()
    mixed_impossibilities()
    triple_points()
    spin_point()
    intersection()
