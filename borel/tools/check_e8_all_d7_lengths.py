"""D7 boundary certificates for E8 m*omega_8. Use sage -python.

No full E8 character construction is needed. The profile exclusion is over QQ.
"""
from functools import lru_cache
from itertools import product
from math import comb, factorial

from sage.all import (
    GF,
    QQ,
    Partitions,
    PolynomialRing,
    QuadraticField,
    TermOrder,
    matrix,
    prod,
    sign,
)


def profiles(m):
    """Exclude profiles by a seven-trace Chebyshev remainder. A profile
    only orders the *multiplicities* of distinct unpinned trace values."""
    base = QQ
    n = 7
    count = 0
    for r in range(min(m, n + 1)):
        for free in range(n + 1):
            for lam in Partitions(free, length=r):
                lam = list(map(int, lam))
                weights = sum(
                    [list(range(1, lam.count(j) + 1)) for j in sorted(set(lam))], []
                )
                S = PolynomialRing(
                    base, r + 1, "c", order=TermOrder("wdegrevlex", weights + [1])
                )
                R = PolynomialRing(S, "X")
                x = R.gen()
                T = [R(2), x]
                for i in range(2, m + n):
                    T.append(x * T[-1] - T[-2])
                factors = []
                u = iter(S.gens())
                L = R(1)
                for j in sorted(set(lam)):
                    h = lam.count(j)
                    f = x**h + sum(next(u) * x ** (h - i) for i in range(1, h + 1))
                    L *= f
                    factors.append((j, f))
                for p in range((n - free) // 2 + 1):
                    q = n - free - p
                    B = (x - 2) ** p * (x + 2) ** q * prod(f**j for j, f in factors)
                    D = B * L
                    W = T[-1] % D
                    conditions = W.list()[6:]
                    I = S.ideal(conditions)
                    count += 1
                    if 1 in I:
                        continue
                    sep = L(2) * L(-2) * (L.discriminant() if r else S(1))
                    J = S.ideal([*conditions, 1 - S.gen(r) * sep])
                    if 1 in J:
                        continue
                    Y = R([J.reduce(w) for w in W.list()[:6]])
                    rkey = {
                        (2, (3,), 2, 2): 4 * T[4] - 6,
                        (4, (3, 2), 0, 2): -4 * T[5] - 6,
                        (4, (3, 3), 0, 1): -4 * T[5] - 6,
                        (6, (3,), 2, 2): 9 * T[4] - 16,
                        (6, (2, 2, 2, 1), 0, 0): -3 * T[4],
                        (6, (1, 1, 1, 1, 1), 1, 1): R(2),
                        (7, (1, 1, 1, 1, 1, 1), 0, 1): R(-2),
                    }
                    key = (m, tuple(lam), p, q)
                    assert key in rkey and Y == rkey[key]
                    yield key
    print("tested", m, count, "profiles")


@lru_cache(None)
def layers(m, p):
    # Doubled orthogonal coordinates, D7 dominant in the first seven.
    N = m + 6
    top = (2 * N, 10, 8, 6, 4, 2, 0, 46 + 2 * m)
    queue = [top]
    sign = {top: 1}
    betas = [b + (1,) for b in product((1, -1), repeat=7) if prod(b) == 1]
    for a in queue:
        for b in betas:
            d = sum(x * y for x, y in zip(a, b)) // 4
            if d <= 0 or top[-1] - a[-1] + d > p:
                continue
            y = [x - d * z for x, z in zip(a, b)]
            order = sorted(range(7), key=lambda i: -abs(y[i]))
            eps = -sign[a] * (-1) ** sum(
                i > j for l, i in enumerate(order) for j in order[l + 1 :]
            )
            w = [abs(y[i]) for i in order]
            if prod(y[:7]) < 0:
                w[-1] *= -1
            status = tuple(w + [y[7]])
            assert all(abs(w[j]) > abs(w[j + 1]) for j in range(6))
            if status in sign:
                assert sign[status] == eps
            else:
                sign[status] = eps
                queue.append(status)
    return sorted((top[-1] - a[-1], a[:-1], e) for a, e in sign.items())


def series(m, p, x, A, B):
    R = x[0].parent()
    Z = PolynomialRing(R, "X")
    X = Z.gen()
    L = prod(X - y for y in x)
    terms = layers(m, p)
    high = max(abs(j) for _, a, _ in terms for j in a) // 2
    U = [Z(1), X]
    for j in range(2, high + 1):
        U.append((X * U[-1] - U[-2]) % L)

    def vec(f):
        return [f[i] for i in reversed(range(7))]

    def row(j, kind):
        r = abs(j) // 2
        a = U[r]
        b = U[r - 1] if r >= 1 else Z(0)
        if j % 2:
            return vec(a - b if kind == 0 else sign(j) * (a + b))
        if kind == 0:
            return vec(a - U[r - 2] if r >= 2 else X if r == 1 else Z(2))
        return vec(sign(j) * b)

    def value(a, kind):
        M = matrix(R, [row(j, kind) for j in a])
        return M.det()

    out = [R(0) for j in range(p + 1)]
    for l, a, e in terms:
        f, g = (A, B) if l % 2 else (R(1), A * B)
        u = f * value(a, 0) if f else R(0)
        v = g * value(a, 1) if g else R(0)
        out[l] += e * (u + v) / 2
    return out


def bounds():
    # Total Milnor number by distinct-trace count g and degree defect.
    for E, values in ((1, [1, 243, 81, 27, 9, 3]), (3, [1, 243, 625, 375, 75, 18])):
        for g in range(2, 8):
            best = 0
            for p in range(3):
                for b in product(range(E + 1), repeat=g):
                    if sum(b) > min(E, g - 2):
                        continue
                    t = [1 + v * (2 if i < p else 1) for i, v in enumerate(b)]
                    best = max(best, prod(t) * max(t) ** (7 - g))
            assert best == values[g - 2]


def counts():
    # Vector-letter lifts, then the simultaneous-negation quotient.
    def lifts(blocks, p, q):
        r = sum(blocks)
        assert p + q + r == 7
        return (
            2**r * factorial(7) // prod(factorial(j) for j in list(blocks) + [p, q])
        )

    def torsion(m):
        N = m + 6
        total = 0
        for p in [1, 1] if N % 2 else [0, 2]:
            r = (N - p) // 2
            total += sum(
                comb(p, j) * comb(r, 7 - j) * 2 ** (7 - j) * factorial(7)
                for j in range(p + 1)
            )
        return total // 2

    a = lifts([3], 2, 2) // 2
    b = lifts([3, 3], 0, 1)
    c = 2 * lifts([3, 2], 0, 2)
    d = 4 * lifts([2, 2, 2, 1], 0, 0) // 2
    assert (a, b, c, d, torsion(6), torsion(7)) == (
        840,
        8960,
        13440,
        161280,
        80640,
        322560,
    )
    losses = {
        2: 4 * a,
        4: 6 * b + 8 * c,
        6: 4 * a + 6 * d + 12 * torsion(6),
        7: 12 * torsion(7),
    }
    degrees = {m: 328320 * m**8 - 2160 * losses.get(m, 0) for m in range(1, 8)}
    assert [degrees[m] for m in (2, 4, 6, 7)] == [
        76792320,
        21168414720,
        547263889920,
        1884338709120,
    ]
    print("Angular losses per D7 facet", losses)
    print("E8 degrees on the first seven multiples", degrees)


def balanced():
    R = PolynomialRing(QQ, "u")
    u = R.gen()
    for m, a, b in ((2, 6, 3), (6, 36, 12)):
        K = series(m, 4, [u] * 3 + [2, 2, -2, -2], R(0), R(0))
        assert K[0][0] == K[0][1] == K[2][0] == K[4][0] == 0
        assert not K[1] and not K[3]
        assert (K[0][2], K[2][1]) == (a, b)
        print("Balanced", m, "coefficient", -QQ(b * b) / (4 * a))


def four():
    # Pin at -2. Scale the radial parameter by the nonzero spin product
    # B at the starting point, so calculations need only Q(sqrt(5)).
    D = QuadraticField(5, "a")
    a = (1 + D.gen()) / 2
    b = 1 - a
    S = PolynomialRing(D, "s")
    s = S.gen()
    for count in (2, 3):
        U = [a] * 3 + [b] * count + [D(-2)] * (4 - count)
        Y = [x - s * (2 + x) / 40 for x in U]
        R = prod((x - 2) / (y - 2) for x, y in zip(Y, U))
        b2 = prod(x - 2 for x in U)
        F = series(4, 2, Y, 0, (1 + R) / 2)
        assert F[0][2] * b2 + F[1][1] * b2 + F[2][0] == QQ(3) / 2
    print("Label four: both second coefficients checked.")


def path(singular, k, a, b, m=6):
    R = singular[0].parent()
    T = PolynomialRing(R, "s")
    s = T.gen()
    N = m + 6
    v = [(a * (2 - u) + b * (2 + u)) / (4 * N) for u in singular]
    X = [u - s * w for u, w in zip(singular, v)]
    X[0] += s * k

    def half(t):
        # exp(1/2 sum log(1+c_i*s))
        r = prod((w + t) / (u + t) for w, u in zip(X, singular))
        return 1 + (r - 1) / 2 - (r - 1) ** 2 / 8

    A = a * half(2)
    B = b * half(-2)
    K = series(m, 3, X, A, B)
    return [sum(K[j][i - j] for j in range(i + 1)) for i in range(4)]


def trip():
    F = GF(97)
    b = F.multiplicative_generator() ** 6
    u = [b**i + b ** (-i) for i in (1, 3, 5, 7)]
    V = PolynomialRing(F, "v")
    count = 0
    for w in u:
        x = [w] + [a for a in u for _ in range(2) if a != w]
        assert all(v**4 - 4 * v**2 + 2 == 0 for v in u)
        for A, B in product(
            prod(v + 2 for v in x).sqrt(all=True), prod(v - 2 for v in x).sqrt(all=True)
        ):
            values = [path(x, F(k), A, B) for k in range(4)]
            C = V.lagrange_polynomial([(F(i), v[-1]) for i, v in enumerate(values)])
            assert all(not any(v[:3]) for v in values)
            assert C.degree() == 3 and C.discriminant()
            count += 1
    assert count == 16
    print("Nonzero cubic discriminants checked in all 16 choices.")


def main():
    bounds()
    got = [len(list(profiles(m))) for m in range(1, 8)]
    assert got == [0, 1, 0, 2, 0, 3, 1]
    balanced()
    four()
    trip()
    counts()


if __name__ == "__main__":
    main()
