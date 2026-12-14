"""Exact fourth-order identities and one-frequency counts for D7.
Run sage -python.
"""
from itertools import combinations, product
from math import comb, factorial

from sage.all import GF, QQ, PolynomialRing, prod

from check_e8_all_d7_lengths import layers
from check_e8_all_d7_lengths_jets import cheb, coeff
from check_e8_all_d7_lengths_review import K, diagonal, s, unity


def symbolic():
    F = PolynomialRing(QQ, "N,a,g").fraction_field()
    N, a, g = F.gens()
    w = 4 - g**2
    R = PolynomialRing(F, "X")
    X = R.gen()
    T, U = cheb(X, 7)
    L = T[4] + w - 2
    B = X * (X**2 - 4) * L
    C = 2 + a * (T[4] - 2)
    Tnext = (T[2] * C + X * (X * X - 4) * C.derivative() / N) / 2
    assert Tnext == coeff(Tnext, T, 6) * T[6] + coeff(Tnext, T, 2) * T[2]
    for e in (1, -1):
        Q = [U[0]] + [U[j] - e * U[j - 1] for j in range(1, 7)]
        P = (X - e) * C + (X**2 - e * X - 2) * C.derivative() / N
        assert not coeff(P, Q, 3)
        assert not coeff(B // (X + 2 * e), Q, 3)
    # Recover the T2 coordinate of the divided difference (B(X)-B(y))/(X-y).
    W = PolynomialRing(R, "t")
    t = W.gen()
    D = sum(
        B[j] * sum(t ** (j - 1 - i) * X**i for i in range(j)) for j in range(1, 8)
    )
    assert coeff(D, cheb(t, 6)[0], 2) == L - 1
    q = (N**2 - 16 * a) / (8 * w)
    Qp = (N * N * (N * N - 1) / 6 - C.derivative(2)(2) - B.derivative(2)(2) * q) / (
        2 * B.derivative()(2)
    )
    d = 2 * w / N**2
    val = d**2 * (-6 * Qp - q - 8 * q * (F(1) / 4 + 8 / w)) + 2 * d * q * (
        1 + 2 / N
    ) * (w - 1)
    for y in (F(0), 2 + g, 2 + g, 2 - g, 2 - g):
        j = (16 - N * N) * a * (y * y - 4 * y + 2) - N**2 * (2 - 2 * a)
        b1 = (3 * y - 4) * (y * y - 4 * y + w) + 4 * y * (y - 4) * (y - 2)
        h = -j / ((y - 4) * b1)
        z = 2 * d - (y - 4) * (y * y - 4 * y + w - 1) / (2 * N)
        val -= h * z * z / 2
    assert val == a * (N * N - 16) * (32 * w - N * N) / (8 * N**4)
    print("Simple-endpoint quartic in QQ(N,a,g) passed.", flush=True)


def counts():
    def row(k, t):
        # Each slot gives (pin?, multiplicity in T_N-R).
        def endpoint(d):
            return (
                [(True, d)] * 2 + [(False, 2 * d)]
                if k == 4
                else [(True, d)] + [(False, 2 * d)] * 2
            )

        def interior(d):
            return [(False, d)] * k

        rows = [endpoint(2), endpoint(1) + interior(2), interior(3), interior(2) * 2]
        profile = rows[t]
        capacities = [range(d + int(pin)) for pin, d in profile]
        val = 0
        mult = 2 if k == 5 and t < 2 else 1
        order = 2 if k == 5 else 4 if t < 2 else 3
        for occ in product(*capacities):
            if sum(occ) != 7:
                continue
            ways = factorial(7) // prod(factorial(n) for n in occ)
            mu = 1
            for n, (pin, d) in zip(occ, profile):
                ways *= 1 if pin else 2**n
                mu *= ((2 * (d - n) + 1) if pin else (d - n)) ** n
            val += ways * mu * order
        assert val * mult % 2 == 0
        return val * mult // 2

    assert [row(4, i) for i in range(4)] == [3360, 322560, 967680, 7741440]
    assert [row(5, i) for i in range(4)] == [161280, 5806080, 16128000, 77414400]
    print("Capacity counts and local factors passed.", flush=True)


def tangents():
    R = PolynomialRing(QQ, "Y")
    Y = R.gen()
    P = PolynomialRing(QQ, "u,v,z")
    u, v, z = P.gens()
    T = cheb(Y, 12)[0]
    for ell in range(2, 13):
        f = T[ell]
        q = (f - 2) // (Y - 2)
        assert (q.derivative() // q.gcd(q.derivative())).degree() == ell // 2 - 1
        # Ordered nonhorizontal tangencies, enforce off-diagonal.
        a = f.derivative()(u)
        I = P.ideal(
            [a - f.derivative()(v), f(u) - f(v) - (u - v) * a, z * a * (u - v) - 1]
        )
        expected = comb(ell - 2, 2) - comb((ell - 1) // 2, 2) - comb(ell // 2, 2)
        assert (0 if 1 in I else I.vector_space_dimension()) == 2 * expected
    print("Independent tangent ideals over QQ through ell=12 passed.", flush=True)


def balanced():
    for ell in range(2, 9):
        m = 4 * ell - 6
        N = m + 6
        rows = [(a, e) for j, a, e in layers(m, 4) if j == 4]
        assert rows == [
            ((2 * N + 4, 14, 12, 8, 6, 4, 2), 1),
            ((2 * N + 4, 14, 12, 10, 4, 2, 0), 1),
        ]
        z = [unity(8)] * 3 + [K(1)] * 2 + [unity(4)] * 2
        v = -(s**2) / (N * unity(4))
        output = diagonal(z, m, 4, [v] * 3 + [0 * s] * 4)
        assert output == -(ell * ell - 1) * s**4 / 8
    print("Balanced endpoints by direct root arcs through ell=8 passed.", flush=True)


def roots():
    for i, j in combinations(range(8), 2):
        for d, e in product((2, -2), repeat=2):
            a = [0] * 8
            a[i], a[j] = d, e
            yield tuple(a)
    for a in product((1, -1), repeat=8):
        if prod(a) == 1:
            yield a


def direct(z):
    """Independent E8 denominator expansion, including angular derivatives.
    N=16, interior contact -4/3, with nonzero Pin velocities.
    """
    N, m = 16, 10
    F = z[0].parent()
    R = PolynomialRing(F, "r")
    r = R.gen()
    w = F(10) / 3
    d = 2 * w / N**2
    a, b = [t + 1 / t for t in z], [t - 1 / t for t in z]
    y = [t * t + t**-2 for t in z]
    vel = []
    for i, x in enumerate(y):
        L = x**4 - 4 * x**2 + w
        if i < 2:
            assert x == (2 if i == 0 else -2)
            v = (b[i] * prod(a[:i] + a[i + 1 :]) - a[i] * prod(b[:i] + b[i + 1 :])) / (
                4 * N
            )
            assert x * v**2 / 2 == d
            vel.append(v * r)
        else:
            assert x * L == 0
            vel.append(
                (2 * d - (x * x - 4) * (L - 1) / (2 * N))
                * r**2
                / (z[i] ** 2 - z[i] ** -2)
            )

    def exp(q):
        return (1 + q + q**2 / 2 + q**3 / 6 + q**4 / 24).truncate(5)

    def monomial(b):
        t = prod(c**h for c, h in zip(z, b))
        return t * exp(sum(v * h / 2 for v, h in zip(vel, b)))

    phi = list(roots())
    assert len(phi) == 240
    value = R(0)
    derivatives = [R(0)] * 7
    for alpha in phi:
        if alpha[-1] != 2:
            continue
        term = monomial([m * j for j in alpha[:7]])
        L = [R(m * j) for j in alpha[:7]]
        active = [b for b in phi if sum(c * t for c, t in zip(alpha, b)) > 0]
        assert len(active) == 57
        for beta in active:
            assert beta[-1] >= 0
            M = r ** beta[-1] * monomial([-j for j in beta[:7]])
            denominator = (1 - M).inverse_series_trunc(5)
            term = (term * denominator).truncate(5)
            for j in range(7):
                L[j] -= beta[j] * (denominator - 1)
        value += term
        for j in range(7):
            derivatives[j] += (term * L[j]).truncate(5)
    assert all(f.valuation() >= 3 for f in derivatives)
    assert value == (F(32) / 27) * (N**2 - 16) * (32 * w - N**2) * r**4 / (
        8 * N**4
    )


def simple():
    F = GF(1609)
    z = list(map(F, [1, 523, 715, 70, 657, 630, 766]))
    for h, e in product((1, -1), repeat=2):
        direct(z[:2] + [h * z[2] ** e] + z[3:])
    print(
        "Simple endpoint from E8 root terms and all seven derivatives passed.",
        flush=True,
    )


if __name__ == "__main__":
    symbolic()
    counts()
    tangents()
    balanced()
    simple()
