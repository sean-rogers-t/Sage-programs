"""Check E8 shared-chain deformation against the Euclidean E8 roots.

Run with sage -python. For each row check the entire first layer and
the common angular dependence of every grade-two root. Verify the
pencil and give absolute irreducibility and pole witnesses independently
of the all-m monodromy argument.
"""
from itertools import combinations, product
from math import prod
from sage.all import (
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    diagonal_matrix,
    matrix,
    vector,
)


def euclidean():
    # Use twice the usual orthonormal coordinates for E8.
    v = [vector(ZZ, [int(i == j) for i in range(8)]) for j in range(8)]
    simple = matrix(
        ZZ,
        [
            v[0] + v[7] - sum(v[1:7]),
            2 * (v[0] + v[1]),
            *[2 * (v[j + 1] - v[j]) for j in range(6)],
        ],
    )
    C = simple * simple.transpose() / 4
    assert C.diagonal() == [2] * 8
    assert {(i + 1, j + 1) for i, j in combinations(range(8), 2) if C[i, j]} == {
        (1, 3),
        (2, 4),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 8),
    }
    assert all(a in (0, 2, -1) for a in C.list())
    inv = simple.inverse()
    raw = [
        2 * (a * v[i] + b * v[j])
        for i, j in combinations(range(8), 2)
        for a, b in product((-1, 1), repeat=2)
    ]
    raw += [vector(ZZ, e) for e in product((-1, 1), repeat=8) if prod(e) == 1]
    roots = set()
    for w in raw:
        r = w * inv
        assert min(r) >= 0 or max(r) <= 0
        roots.add(tuple(map(int, vector(ZZ, r))))
    assert len(roots) == 240
    return [r for r in roots if min(r) >= 0]


def names(tail):
    for n in range(len(tail) + 1):
        for z in combinations(tail, n):
            yield "".join(z)


def chain(s, x):
    return [prod(x[int(i)] for i in s[:j]) for j in range(len(s) + 1)]


def check_layers():
    roots = euclidean()
    R = PolynomialRing(ZZ, "x", 8)
    x = (None, *R.gens())
    count = 0
    for pair, b, opts in (
        ("23", "45678", "1"),
        ("25", "431", "678"),
        ("35", "42", "1678"),
    ):
        i, j = map(int, pair)
        u = chain(b, x)
        T = sum(u)
        E = sum(a * c for a, c in combinations(u, 2))
        for extra in names(opts):
            S = sorted(map(int, pair + extra))
            satellites = {
                2: "",
                3: "" if 1 in S else "1",
                5: "678"[: next((l for l, k in enumerate((6, 7, 8)) if k in S), 3)],
            }
            p = x[i] * sum(chain(satellites[i], x))
            q = x[j] * sum(chain(satellites[j], x))
            layers = {(d, a): R(0) for d in (1, 2) for a in range(3)}
            for r in roots:
                d = sum(r[k - 1] for k in S)
                if d not in (1, 2):
                    continue
                assert max(r[i - 1], r[j - 1]) <= 1
                layers[d, r[i - 1] + r[j - 1]] += prod(a**c for a, c in zip(x[1:], r))
            assert layers[1, 1] == (p + q) * T and layers[2, 2] == p * q * E
            coeff, rem = layers[2, 1].quo_rem(T)
            assert not rem
            for h in [coeff, layers[1, 0], layers[2, 0]]:
                assert not set(h.variables()) & {x[int(t)] for t in b}
            print(
                "".join(map(str, S)), pair, b, satellites[i], satellites[j], flush=True
            )
            count += 1
    assert count == 26
    B = PolynomialRing(QQ, "z", 4)
    T, E, s, t = B.gens()
    for d, e in product((0, 1), repeat=2):
        expr = ((1 - 2 * s) + (1 - 2 * t)) * (T**2 - 2 * E) / 2 - E
        expr -= (d * (1 - s) + e * (1 - t)) * (T**2 - E)
        c = -3 + d + e + (2 - d) * s + (2 - e) * t
        assert expr.derivative(E) == c and c.subs({s: 0, t: 0}) < 0


def kernel(m):
    A = PolynomialRing(ZZ, "u", m + 1)
    *u, H = A.gens()
    W = matrix(A, m, m - 2)
    for i in range(2, m):
        W[0, i - 2] = u[1] - u[i]
        W[1, i - 2] = u[i] - u[0]
        W[i, i - 2] = u[0] - u[1]
    assert not vector(A, u) * W and not vector(A, [1] * m) * W
    diag = diagonal_matrix(A, u)
    hess = matrix(A, m, m)
    for i, j in combinations(range(m), 2):
        for a, b in product((i, j), repeat=2):
            hess[a, b] += u[i] * u[j]
    assert not W.transpose() * (hess - sum(u) * diag + 2 * diag**2) * W
    L = sum(
        (u[i] - u[j]) ** 2
        * prod(u[k] * (H + u[k]) for k in range(m) if k not in (i, j))
        for i, j in combinations(range(m), 2)
    )
    assert (W.transpose() * (H * diag + diag**2) * W).det() == (u[0] - u[1]) ** (
        2 * m - 6
    ) * L
    # In reciprocal variables, verify the coefficient formula without
    # using the product-one relation.
    w = u
    P = prod(1 + H * a for a in w)
    g = sum(
        (w[i] - w[j]) ** 2 * prod(1 + H * w[k] for k in range(m) if k not in (i, j))
        for i, j in combinations(range(m), 2)
    )
    assert H * g == m * sum(w) * P - (m + H * sum(w)) * P.derivative(H)


def specialize(m):
    A = PolynomialRing(QQ, "z")
    z = A.gen()
    K = A.fraction_field()
    B = PolynomialRing(K, "H")
    H = B.gen()
    u = [K(z), *map(K, range(1, m - 1))]
    u.append(1 / prod(u))
    assert prod(u) == 1
    g = sum(
        (u[i] - u[j]) ** 2
        * prod(u[k] * (H + u[k]) for k in range(m) if k not in (i, j))
        for i, j in combinations(range(m), 2)
    )
    assert g.degree() == m - 2
    den = A((g[m - 3] / g[m - 2]).denominator())
    assert den.degree() > 0 and den.gcd(z * sum(u).numerator()).degree() == 0
    print("pole", m, den.monic())
    if m == 3:
        return
    D = PolynomialRing(QQ, "H")
    y = D([a(1) for a in g.list()])
    assert not y(-1) and y.derivative()(-1)
    p = 31
    q = D([a(5) for a in g.list()]).change_ring(GF(p))
    assert q.degree() == m - 2 and q.is_irreducible()
    print("irreducibility", m, y.derivative()(-1), p, q)


if __name__ == "__main__":
    check_layers()
    for m in (3, 4, 6):
        kernel(m)
        specialize(m)
    print("PASS E8 shared chains")
