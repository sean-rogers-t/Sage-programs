"""Independent first-order arc tests and exact coefficient identities for D7.
Run via sage -python.
"""
from itertools import product

from sage.all import QQ, PolynomialRing, QuadraticField, prod
from check_e8_all_d7_lengths import layers, series
from check_e8_all_d7_lengths_review import unity, diagonal, velocity


def cheb(X, d):
    T = [X.parent()(2), X]
    U = [X.parent()(1), X]
    for j in range(2, d + 1):
        T.append(X * T[-1] - T[-2])
        U.append(X * U[-1] - U[-2])
    return T, U


def coeff(Y, C, j):
    for h in reversed(range(j, len(C))):
        a = Y[h]
        Y -= a * C[h]
    return a


def symbolic():
    F = PolynomialRing(QQ, "N").fraction_field()
    N = F.gen()
    S = PolynomialRing(F, "X")
    X = S.gen()
    T, U = cheb(X, 6)
    for A, D in ((1, 0), (0, 1)):
        v = (A * (2 - X) + D * (2 + X)) / (4 * N)
        beta = v[1]
        c = (N + 6) * beta
        for j in range(6):
            R = T[j]
            J = (j * j - N * N) * R
            H = (J(-2) - J(2)) / (4 * N**2)
            F2 = coeff((X * R + (X * X - 4) * R.derivative() / N) / 2, T, 2)
            F3 = 0
            for e, M in ((1, A), (-1, D)):
                B = [U[0]] + [U[j] - e * U[j - 1] for j in range(1, 7)]
                Y = (X - e) * R + (X * X - e * X - 2) * R.derivative() / N
                F3 += M * coeff(Y, B, 3) / 4
            ZF2 = c * F2 - coeff(v * J, T, 2) / (2 * N)
            # Polynomial division by the monic quartic denominator.
            residue = ((X * v * J) % ((X**2 - 4) ** 2))[3]
            Z3f = (3 * N + F(19) / 2) * beta * H + residue / N**2
            G2 = F2 - H / 2
            G3 = F3 - ZF2 + Z3f / 3
            assert 2 * N**2 * G2 == (0, N + 1, 0, -3 * (N - 3), 0, -(N**2 - 25))[j]
            assert (
                24 * N**3 * G3
                == (
                    0,
                    (A - D) * (N + 1) * (4 * N + 17),
                    8 * (A + D) * (N + 1) * (N + 2),
                    -27 * (A - D) * (N - 3),
                    -16 * (A + D) * (N * N - 16),
                    -(A - D) * (N - 5) * (23 * N - 35),
                )[j]
            )
    print("Quadratic and cubic coefficients agree in QQ(N).", flush=True)


def arc(z, m):
    K = z[0].parent()
    S = PolynomialRing(K, "X")
    X = S.gen()
    H = PolynomialRing(K, "t")
    t = H.gen()
    N = m + 6
    T, U = cheb(X, N + 1)
    a = [r + 1 / r for r in z]
    d = [r - 1 / r for r in z]
    A, D = prod(a), prod(d)
    x = [r**2 + r**-2 for r in z]
    B = prod(X - y for y in x)
    Q, R = T[N].quo_rem(B)
    f = R[6]
    q = [Q(y) for y in x]
    b = [B // (X - y) for y in x]
    v = (A * (2 - X) + D * (2 + X)) / (4 * N)
    alpha, beta = v[0], v[1]
    c = (N + 6) * beta
    # Evaluate the log vector without dividing by a vanishing b_i.
    logv = [
        (-d[i] * prod(a[:i] + a[i + 1 :]) + a[i] * prod(d[:i] + d[i + 1 :])) / (4 * N)
        for i in range(7)
    ]
    Xarc = [u + t * (r * r - r**-2) * w for u, r, w in zip(x, z, logv)]
    Aarc = prod(y + t * w * h / 2 for y, h, w in zip(a, d, logv)).truncate(2)
    Darc = prod(h + t * w * y / 2 for y, h, w in zip(a, d, logv)).truncate(2)
    F = series(m, 2, Xarc, Aarc, Darc)
    assert F[0][0] == f
    assert F[1][0] == F[0][1] + c * f
    Vbeta = (Darc[1] - Aarc[1]) / (4 * N)
    J = (X * X - 4) * R.derivative(2) + X * R.derivative() - N**2 * R
    h = (J(-2) - J(2)) / (4 * N**2)
    P = sum(
        B.derivative()(p) * (X + p) / (2 * p) - p * X * ((B - B(p)) // (X - p)) / 4
        for p in (-2, 2)
    )
    Theta, left = (P + 2 * N**2 * alpha * beta).quo_rem(X * X - 4)
    assert not left
    psi = (2 * N + K(7) / 2) * beta * v + (X * X - 4) * Theta / (2 * N**2)
    arcD2 = F[1][1] + c * F[1][0]
    assert arcD2 == h + (N + 6) * (Vbeta + 2 * N * beta**2) * f + sum(
        psi(y) * w for y, w in zip(x, q)
    )
    P = (X * R + (X * X - 4) * R.derivative() / N) / 2
    val = P + sum((y * y - 4) * w * L / (2 * N) for y, w, L in zip(x, q, b))
    assert F[2][0] == coeff(val % B, T[:7], 2)


def checks():
    K = QuadraticField(-1, "i")
    i = K.gen()
    for m in (1, 2, 5, 8, 14):
        N = m + 6
        assert layers(m, 3) == [
            (0, (2 * N, 10, 8, 6, 4, 2, 0), 1),
            (1, (2 * N + 1, 11, 9, 7, 5, 3, -1), -1),
            (2, (2 * N + 2, 12, 10, 8, 6, 2, 0), 1),
            (3, (2 * N + 3, 13, 11, 9, 5, 3, 1), -1),
        ]
        for z in (
            [2, 3, 4, 5, 6, 7, 8],
            [2, 2, 2, -3, 3, 4, 4],
            [1, 2, 2, 3, 4, 5, 6],
            [i, 2, 2, 3, 4, 5, 6],
            [1, i, 2, 3, 4, 5, 6],
            [1, 1, i, i, 2, 3, 4],
        ):
            arc(list(map(K, z)), m)
    print(
        "Thirty exact angular derivatives through D7 determinants passed.", flush=True
    )


def cubic():
    b = unity(32)
    for j in (1, 3, 5, 7):
        base = [b**j] + [b**r for r in (1, 3, 5, 7) for _ in range(2) if r != j]
        for a, h in product((1, -1), repeat=2):
            z = [a * base[0] ** h] + base[1:]
            A = prod(t + 1 / t for t in z)
            D = prod(t - 1 / t for t in z)
            val = diagonal(z, 6, 3, velocity(z, 6, 0))
            assert val.valuation() == 3 and val[3] == 4 * (A + D) / 27
    print("Sixteen cubic constants agree with the direct E8 root sum.", flush=True)


if __name__ == "__main__":
    symbolic()
    checks()
    cubic()
