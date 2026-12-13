"""Exact local checks of the strictly dominant A3 log determinant."""

from copy import copy
from itertools import permutations
from sage.all import CyclotomicField, PolynomialRing, PowerSeriesRing, QQ, matrix, prod


def alternant(p, q, r, x, y, z, cutoff):
    terms = (p + q + r, q + r, r, 0)
    N = 0
    for v in permutations(terms):
        a = terms[0] - v[0]
        b = terms[0] + terms[1] - v[0] - v[1]
        c = v[3]
        # In the uses below at most one variable has nonzero constant.
        if sorted([a, b, c])[1] > cutoff:
            continue
        sign = (-1) ** sum(v[i] < v[j] for i in range(4) for j in range(i))
        N += sign * x**a * y**b * z**c
    D = prod(1 - t for t in [x, y, z, x * y, y * z, x * y * z])
    return N, D


def minus_one(p, q, r):
    R = PolynomialRing(QQ, names=("w", "y", "z"))
    w, y, z = R.gens()
    x = w - 1
    a = QQ(3 * p + 2 * q + r - 6) / 4
    b = QQ(p + 2 * q + 3 * r - 6) / 4
    c = QQ(p + 2 * q + r - 4) / 2

    def cut(f, m):
        return R({u: d for u, d in f.dict().items() if sum(u) <= m})

    N, D = alternant(p, q, r, y, x, z, 5)
    g = 1 - D / 2
    f = cut(N * sum(g**j for j in range(6)) / 2, 5)
    assert not cut(f * D - N, 5)

    def DF(F):
        return [
            x * F.derivative(w) - c * F,
            y * F.derivative(y) - a * F,
            z * F.derivative(z) - b * F,
        ]

    J = matrix([DF(F) for F in DF(f)]).det()
    E = b * b * y + a * a * z
    if q % 2 == 0:
        By = 1 if p > 2 else -QQ(2) / q
        Bz = 1 if r > 2 else -QQ(2) / q
        Q = 4 * By * b * b * y * y + 4 * Bz * a * a * z * z - (b - a) ** 2 * y * z
        assert Q.subs({z: -((b / a) ** 2) * y})
        # Formula (7) uses w=f/(q/2), differing from x+1 only at higher
        # order. Their linear parts agree.
        d0 = QQ(q) / 2
        C = int(p == 3) * b * b * y**3 + int(r == 3) * a * a * z**3
        assert cut(J, 3) == -(d0**3) * (w * w * E + w * Q - 9 * C / d0)
    else:
        cy = 2 if p == 2 else 6
        cz = 2 if r == 2 else 6
        tau = 1 + QQ(4) / (q * q - 1)
        Q = (
            b * b * (cy - tau) * y * y
            + a * a * (cz - tau) * z * z
            + 2 * tau * a * b * y * z
        )
        assert Q.subs({z: -((b / a) ** 2) * y})
        expected = (w - y - z) * E + Q
        assert cut(J, 2) == expected * QQ(q * q - 1) / 4
    print("middle minus one", p, q, r, flush=True)


def arc(p, q, r, order, mode):
    # Use direct formal torus arcs. Evaluate the full determinant and its
    # transverse derivative before substituting the implicit angular root.
    K = CyclotomicField(order)
    x0 = K.zeta(order)
    R = PolynomialRing(K, names=("x", "y", "z"))
    x, y, z = R.gens()
    n = 30
    if mode == "equal":
        N, D = alternant(p, q, r, y, x, z, n)
        a, b, c = [
            QQ(e) / 4
            for e in (
                3 * p + 2 * q + r - 6,
                p + 2 * q + 3 * r - 6,
                2 * p + 4 * q + 2 * r - 8,
            )
        ]
    else:
        N, D = alternant(p, q, r, x, y, z, n)
        c, a, b = [
            QQ(e) / 4
            for e in (
                3 * p + 2 * q + r - 6,
                2 * p + 4 * q + 2 * r - 8,
                p + 2 * q + 3 * r - 6,
            )
        ]
    P = PowerSeriesRing(K, "u", default_prec=n)
    u = P.gen().add_bigoh(n)
    if mode == "equal":
        assert p == r and p % 2
        H = -4 * (1 + x0**2) / (1 + x0) - 4 * (1 + x0) / a
        z0 = -u + H * u**2
        expected = p + 1
    elif mode == "shared":
        assert x0 == -1 and p % 2 == q % 2 == 0 and r % 2
        By = 1 if q > 2 else -QQ(2) / p
        z0 = -4 * By * (b / a) ** 2 * u**2
        expected = q + 3 * r
    else:
        assert b * (q + r) == a * r and x0 != -1
        z0 = -(1 + x0) * (b / a) ** 2 * u
        expected = q + 2 * r + 2
    point = P(x0).add_bigoh(n)
    for _ in range(6):
        point -= N(point, u, z0) / N.derivative(x)(point, u, z0)
    assert not N(point, u, z0)

    def ev(f):
        return f(point, u, z0)

    # Log derivatives via a direct third-order Taylor jet in three formal
    # increments. Compute quotient derivatives by the product rule.
    coords = [x, y, z]
    labels = [c, a, b]

    def raw(f, idx):
        for i in idx:
            f = coords[i] * f.derivative(coords[i])
        return ev(f)

    from functools import lru_cache
    from itertools import combinations

    @lru_cache(None)
    def value(idx):
        # (D-a)_{idx} N = sum D_{S} denominator * value(complement).
        h = N
        for i in idx:
            h = coords[i] * h.derivative(coords[i]) - labels[i] * h
        y = ev(h)
        for t in range(1, len(idx) + 1):
            for S in combinations(range(len(idx)), t):
                y -= raw(D, [idx[i] for i in S]) * value(
                    tuple(idx[i] for i in range(len(idx)) if i not in S)
                )
        return y / ev(D)

    H = matrix([[value((i, j)) for j in range(3)] for i in range(3)])
    G = matrix(
        [[value((0, i, j)) + c * value((i, j)) for j in range(3)] for i in range(3)]
    )

    def det(M):
        return sum(
            M[0, j]
            * (
                M[1, (j + 1) % 3] * M[2, (j + 2) % 3]
                - M[2, (j + 1) % 3] * M[1, (j + 2) % 3]
            )
            for j in range(3)
        )

    L = P.zero()
    for i in range(3):
        A = copy(H)
        A.set_row(i, G.row(i))
        L += det(A)
    assert det(H).valuation() == expected
    assert L.valuation() >= 3 if mode in ("equal", "shared") else L.valuation() >= 2
    print(mode, p, q, r, order, "order", expected, flush=True)


if __name__ == "__main__":
    for p, q, r in [
        (2, 8, 56),
        (2, 2, 2),
        (2, 4, 3),
        (3, 2, 3),
        (5, 4, 7),
        (2, 3, 2),
        (2, 3, 7),
        (4, 5, 6),
    ]:
        minus_one(p, q, r)
    arc(5, 3, 5, 3, "equal")
    arc(4, 2, 3, 2, "shared")
    arc(40, 4, 6, 4, "tangent")
