"""Upper bounds for D7 singularities of given endpoint contact.
Run via sage -python.
"""
from itertools import product
from math import factorial

from sage.all import QQ, PolynomialRing, gcd, prod, ZZ

A = PolynomialRing(QQ, "N")
N = A.gen()
K = N * N
B = PolynomialRing(A, "X")
X = B.gen()


def interpolate(p, q, e):
    coeff = [
        A(2) * prod(K - j * j for j in range(i)) / factorial(2 * i) for i in range(p)
    ]
    P = sum(coeff[i] * (X - 2) ** i for i in range(p))
    for j in range(q):
        d = e * (-1) ** j * coeff[j] - P(X - 2)[j]
        P += d * QQ(-4) ** (-p) * (X - 2) ** p * (X + 2) ** j
    return P


def ode(P):
    return (X * X - 4) * P.derivative(2) + X * P.derivative() - K * P


def linear(P):
    c5 = P[5]
    c3 = P[3] + 5 * c5
    c1 = P[1] + 3 * c3 - 5 * c5
    return (N + 1) * c1 - 3 * (N - 3) * c3 - (N * N - 25) * c5


def cubic(P):
    c1 = P[1] + 3 * P[3] + 10 * P[5]
    c2 = P[2] + 4 * P[4]
    c3 = P[3] + 5 * P[5]
    c4 = P[4]
    c5 = P[5]
    return (
        (N + 1) * (4 * N + 17) * c1
        - 27 * (N - 3) * c3
        - (N - 5) * (23 * N - 35) * c5
        + 8 * (N + 1) * (N + 2) * c2
        - 16 * (N * N - 16) * c4
    )


def test_polynomial(case, p, q, e):
    P = interpolate(p, q, e)
    D = (X - 2) ** p * (X + 2) ** q
    h = A(1)
    V = P
    if case == "triple":
        J0, J1 = ode(P), ode(D)
        E = (X * X - 4) * (J1 * P.derivative() - J0 * D.derivative()) ** 2 - K * (
            (J1 * P - J0 * D) ** 2 - 4 * J1**2
        )
        while E(2) == 0:
            E = E // (X - 2)
        while E(-2) == 0:
            E = E // (X + 2)
    else:
        if case == "C2":
            h = linear(D)
            V = h * P - linear(P) * D
        if case == "C3":
            h = linear(D) * cubic(D * X) - cubic(D) * linear(D * X)
            a = -linear(P) * cubic(D * X) + cubic(P) * linear(D * X)
            b = -linear(D) * cubic(P) + cubic(D) * linear(P)
            V = h * P + (a + b * X) * D
        E = (X * X - 4) * V.derivative() ** 2 - K * (V**2 - 4 * h * h)
        assert E % D == 0
        E = E // D
    c = gcd(E.list())
    F = B([v // c for v in E.list()])
    return h, V, c, F


def spectral(F, case):
    R = PolynomialRing(A, "Y")
    Y = R.gen()
    S = PolynomialRing(R, "t")
    t = S.gen()
    P = S(list(map(R, F.list())))
    w = t * t - 4
    if case == "six":
        w *= t
    if case == "C3":
        w = (t - 2) * (3 * t - 2)
    return P.resultant(Y - w)


def nonzero(f, n=250):
    a = f(N + n)
    assert a[0] and all(v * a[0] >= 0 for v in a.list())


def bound(H, idx, sq, outer):
    a = [v(N + 250) for v in H.list()]
    # Require coefficient-wise strict dominance after shift N -> N+250.
    assert a[idx][0]
    assert all(v * a[idx][0] >= 0 for v in a[idx].list())
    for j in range(1 + max(v.degree() for v in a)):
        v = abs(a[idx][j]) - sum(
            abs(z[j]) * sq ** max(0, idx - i) * outer ** max(0, i - idx)
            for i, z in enumerate(a)
            if i != idx
        )
        assert v >= 0 and (j != 0 or v > 0)


def height(h, V):
    a = [v(N + 250) for v in V.list()]
    b = h(N + 250)
    assert all(v in ZZ for v in h.list())
    assert h.degree() <= 4
    assert max(v.degree() for v in V.list()) <= 16
    for j in range(17):
        assert ((N + 250) ** 16)[j] >= sum(abs(v[j]) for v in a)
    for j in range(6):
        assert ((N + 250) ** 5)[j] >= abs(b[j])
    assert 2**245 > (250**5) ** 6
    assert 2**245 > 33 * 250**16
    assert 2 * 250**30 > 251**30


def small(case, p, q):
    R = PolynomialRing(QQ, "x")
    x = R.gen()
    D = (x - 2) ** p * (x + 2) ** q
    a, b = R(2), x
    for n in range(2, 250):
        a, b = b, x * b - a
        if n < 8:
            continue
        P, U = b.quo_rem(D)
        if case == "six":
            assert P.gcd(P.derivative()) == 1
            assert P(2) * P(-2)
        if case == "triple":
            T = P.derivative()
            assert T.gcd(T.derivative()) == 1
        if case == "C2":
            l = linear(D)(n)
            rat = -linear(U)(n)
            if not l:
                assert rat
                continue
            T = P - rat / l
            assert T.gcd(T.derivative()) == 1
        if case == "C3":
            f = linear(D)(n)
            g = cubic(D)(n)
            j = linear(D * x)(n)
            k = cubic(D * x)(n)
            l = f * k - g * j
            assert l
            c = linear(U)(n)
            d = cubic(U)(n)
            T = P - ((-c * k + d * j) + (-f * d + g * c) * x) / l
            assert T.gcd(T.derivative()) == 1


def cases():
    for case, total in (("six", 6), ("triple", 5), ("C2", 5), ("C3", 4)):
        for q in range((total // 2 + 1) if total != 4 else 1):
            p = total - q
            small(case, p, q)
            for e in [1, -1] if q else [1]:
                h, V, c, F = test_polynomial(case, p, q, e)
                nonzero(c)
                nonzero(h)
                nonzero(F.leading_coefficient())
                if case == "six":
                    nonzero(F(0))
                    nonzero(F(2))
                    nonzero(F(-2))
                if case in ("C2", "C3"):
                    assert F.degree() <= 6
                    height(h, V)
                H = spectral(F, case)
                idx, outer = H.degree(), 1
                if case == "C2":
                    idx, outer = 3, 13
                if case == "C3":
                    idx, outer = 4, 55
                sq = (2 * (p - q)) ** 2 if case == "triple" else 1
                bound(H, idx, sq, outer)
                print(case, p, q, e, "degree", F.degree(), "index", idx, flush=True)


def radius():
    R = PolynomialRing(QQ, "z")
    z = R.gen()

    def inverse4(P):
        return P.inverse_series_trunc(4)

    def norm(P):
        return sum(abs(v) for v in P.list())

    def base(j):
        return QQ((j + 1) * 150**j * factorial(12)) / factorial(2 * j + 12)

    A = R([base(j) for j in range(12)])
    L = inverse4(A)
    err = sum(
        base(j) * sum(r * r for r in range(6, j + 6)) / 250**2 for j in range(12)
    )
    tail = 8 * base(12) / 7
    assert base(13) < base(12) / 8
    assert norm(L * A - 1) + norm(L) * (err + tail) < QQ(1) / 3
    for n in range(13, 250):
        c = prod([])
        v = []
        for j in range(n - 5):
            if j:
                c *= 1 - QQ((j + 5) ** 2) / (n * n)
            v.append(base(j) * c)
        P = R(v)
        assert norm(inverse4(P) * P - 1) < QQ(1) / 3

    def b(j):
        return QQ(
            (j + 1)
            * 2
            * 150**j
            * prod(1 - QQ(i * i) / (13**2) for i in range(1, j + 1))
        ) / factorial(2 * j + 2)

    assert b(1) <= 25 and b(2) >= 175 and b(3) >= 600 and b(4) >= 1100
    print("Single pin disk bound passed.", flush=True)


def compositions(n, r):
    if r == 1:
        yield [n]
    else:
        for a in range(1, n - r + 2):
            for rem in compositions(n - a, r - 1):
                yield [a] + rem


def ranks():
    best = [0, 0]
    for g in range(2, 8):
        for p in range(3):
            for v in product(range(4), repeat=g):
                if sum(v) > min(3, g - 2):
                    continue
                for t in compositions(7, g):
                    h = sum(t[:p]) + sum(v[:p])
                    if h > 5:
                        continue
                    if h == 5:
                        if any(t[i] + v[i] > 1 for i in range(p, g)):
                            continue
                        if p == 1 and g >= 5:
                            continue
                    mu = prod(
                        (1 + v[i] * (2 if i < p else 1)) ** t[i] for i in range(g)
                    )
                    best[0] = max(best[0], mu)
                    if h < 5 and (p != 1 or h < 4):
                        best[1] = max(best[1], mu)
    assert best == [108, 81]
    print("Formal upper bounds for all profiles and both tests zero:", best, flush=True)


if __name__ == "__main__":
    cases()
    radius()
    ranks()
