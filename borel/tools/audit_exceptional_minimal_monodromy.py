"""Independent Euclidean reconstruction. Run with Python 3 and SymPy.

Uses A7 coordinates instead of Weyl-orbit generation, determinant interpolation
instead of polynomial matrices, and a polynomial sign norm over the prime field.
No repository data or code are imported.
"""
from itertools import combinations, permutations
from math import comb
from collections import defaultdict
from sympy import Matrix, Poly, symbols, Rational, eye

X = symbols("X")
P = 1009
L = 1000003

TESTS = {
    6: (
        [19, 23, 551, 127, 258, 604],
        [268, 38, 1, 150, 679, 601],
        870,
        [1, 180, 486, 690, 905, 583],
        741,
        [1000001, 640505, 552750, 252832, 331369, 775826],
    ),
    7: (
        [41, 986, 685, 80, 783, 572, 587],
        [520, 220, 39, 89, 445, 429, 72],
        973,
        [1, 884, 275, 569, 613, 529, 198],
        666,
        [1000001, 748533, 289012, 396164, 680262, 60943, 548416],
    ),
}


def model(n):
    E = eye(8).tolist()

    def diff(i, j):
        return [a - b for a, b in zip(E[i], E[j])]

    def half(I):
        return [Rational(1 if i in I else -1, 2) for i in range(8)]

    A = Matrix([diff(0, 1), half({3, 4, 5, 6}), *[diff(i, i + 1) for i in range(1, 6)]])
    C = A * A.T
    roots = Matrix(
        [diff(i, j) for i, j in permutations(range(8), 2)]
        + [half(I) for I in combinations(range(8), 4)]
    )
    coords = roots * A.T * C.inv()
    if n == 6:
        W = Matrix([(roots.row(i) * A.T)[:6] for i in range(126) if coords[i, 6] == 1])
        coords = Matrix(
            [list(coords.row(i)[:6]) for i in range(126) if coords[i, 6] == 0]
        )
    else:
        V = Matrix(
            [
                [s * Rational(3 if k in I else -1, 4) for k in range(8)]
                for s in [1, -1]
                for I in combinations(range(8), 2)
            ]
        )
        W = V * A.T
    C = C[:n, :n]
    assert all(a.is_Integer for a in W)
    assert len(set(map(tuple, W.tolist()))) == {6: 27, 7: 56}[n]
    assert tuple(eye(n).row(0 if n == 6 else 6)) in map(tuple, W.tolist())
    assert (
        Matrix(
            [
                [r[i] * r[j] for i in range(n) for j in range(i, n)]
                for r in coords.tolist()
            ]
        ).rank()
        == n * (n + 1) // 2
    )
    return [tuple(map(int, w)) for w in W.tolist()], C.inv()


def det(M):
    a = [list(row) for row in M]
    v = 1
    for i in range(len(a)):
        j = next((k for k in range(i, len(a)) if a[k][i] % P), None)
        if j is None:
            return 0
        if j != i:
            a[i], a[j] = a[j], a[i]
            v = -v
        v = v * a[i][i] % P
        inv = pow(a[i][i], -1, P)
        for k in range(i + 1, len(a)):
            factor = a[k][i] * inv % P
            a[k] = [(u - factor * w) % P for u, w in zip(a[k], a[i])]
    return v


def powpoly(g, e, f):
    a = Poly(1, X, modulus=P)
    while e:
        if e % 2:
            a = (a * g) % f
        g = (g * g) % f
        e //= 2
    return a


def section(n, W):
    first, second, r, v, cube, _ = TESTS[n]

    def data(t, z):
        coeff = []
        for w in W:
            a = pow(z, w[0], P)
            for x, k in zip(t, w):
                a = a * pow(x, k, P) % P
            coeff.append(a)
        return [
            [sum(a * w[i] * w[j] for a, w in zip(coeff, W)) % P for i in range(n)]
            for j in range(n)
        ], coeff

    # Degree <=2n follows from the minuscule weights in this direction.
    assert set(w[0] for w in W) == {-1, 0, 1}
    nodes = range(1, 2 * n + 2)
    V = Matrix([[pow(x, i, P) for i in range(2 * n + 1)] for x in nodes])
    coeff = V.inv_mod(P) * Matrix([x**n * det(data(first, x)[0]) % P for x in nodes])
    f = Poly(sum(a * X**i for i, a in enumerate(coeff)), X, modulus=P)
    assert f.degree() == 2 * n and f.eval(0)
    x = Poly(X, X, modulus=P)
    g = x
    for i in range(1, 2 * n + 1):
        g = powpoly(g, P, f)
        if i <= n:
            assert f.gcd(g - x).degree() == 0
    assert g == x
    H, a = data(second, r)
    assert not any(x % P for x in Matrix(H) * Matrix(v))
    assert det([row[1:] for row in H[1:]])
    assert (
        sum(c * sum(x * y for x, y in zip(v, w)) ** 3 for c, w in zip(a, W)) % P == cube
    )
    print(n, "irreducible degree", 2 * n, "nonzero kernel cubic", cube)


def norm(rad):
    # f -> f(X+sqrt(a)) f(X-sqrt(a)) by parity-separated binomials.
    f = [0, 1]
    for a in rad:
        c, d = ([0] * len(f) for _ in range(2))
        for k, b in enumerate(f):
            for j in range(k + 1):
                z = d if j % 2 else c
                z[k - j] = (z[k - j] + b * comb(k, j) * pow(a, j // 2, L)) % L
        f = [0] * (2 * len(c) - 1)
        for i, r in enumerate(c):
            for j, s in enumerate(c):
                f[i + j] = (f[i + j] + r * s - a * d[i] * d[j]) % L
    return f[0]


def normal(n, W, Q):
    # Collect all repeated midpoints of maximal facets directly.
    pairs = defaultdict(list)
    for r, s in combinations(W, 2):
        pairs[tuple(a + b for a, b in zip(r, s))].append(
            tuple(a - b for a, b in zip(r, s))
        )
    B = TESTS[n][-1]
    dot = lambda u: sum(a * b for a, b in zip(u, B)) % L
    accepted = []
    count = 0
    for center, axes in pairs.items():
        if len(axes) != n - 1:
            continue
        h = Q * Matrix(center)
        if list(Matrix(W) * h).count(max(Matrix(W) * h)) != 2 * (n - 1):
            continue
        assert (Matrix(center).T * h)[0] == 2 * max(Matrix(W) * h)
        assert Matrix(axes) * Q * Matrix(axes).T == 4 * eye(n - 1)
        count += 1
        rad = [(dot(center) ** 2 - dot(axis) ** 2) % L for axis in axes]
        if norm(rad) == 0:
            assert dot(center)
            scale = pow(dot(center), -2, L)
            # Reconstruct genuine smooth data in the selected facet.
            y = [pow(a * scale % L, (L + 1) // 4, L) for a in rad]
            assert all(
                v and v * v % L == a * scale % L and (v * v - 1) % L
                for v, a in zip(y, rad)
            )
            sums = {0}
            for v in y:
                sums = {(a + b) % L for a in sums for b in [v, -v]}
            assert 0 in sums
            accepted.append(center)
    assert count == {6: 27, 7: 126}[n]
    assert len(accepted) == n - 5 and all(
        not any(v[1:]) and abs(v[0]) == 1 for v in accepted
    )
    print(n, count, "cross facets, admitted doubled centers", accepted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for n in [6, 7]:
        W, Q = model(n)
        section(n, W)
        normal(n, W, Q)
