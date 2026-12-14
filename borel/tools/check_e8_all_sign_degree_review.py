"""Independent E8 sign-degree test by complete functions and confluent spin alternants."""
from functools import lru_cache
from math import comb
from sage.all import QQ, ZZ, gcd, vector, GF, PolynomialRing, matrix, CartanMatrix

C = CartanMatrix("E8")
B = C.inverse()
R = PolynomialRing(GF(65537), "z")
z = R.gen()


def D(f):
    return z * f.derivative()


@lru_cache(None)
def jet(k):
    if k < 0:
        return (R.zero(),) * 3

    def h(s, a, b):
        return sum(
            (
                comb(a + i - 1, i) * comb(b + s - i - 1, s - i) * z**i
                for i in range(s + 1)
            ),
            R.zero(),
        )

    return h(k, 2, 5), 2 * z * h(k - 1, 4, 5), 2 * h(k - 1, 2, 7)


@lru_cache(None)
def hook(d):
    h = max(k + 1 for k, p in enumerate(d) if p)
    L = [sum(d[i:]) for i in range(h)]
    values = [[jet(L[i] - i + j) for j in range(h)] for i in range(h)]
    A = matrix(R, [[w[0] for w in row] for row in values])
    T = [A.det()]
    for r in (1, 2):
        Q = R.zero()
        for i in range(h):
            M = A.__copy__()
            M[i] = [w[r] for w in values[i]]
            Q += M.det()
        T.append(Q)
    return T


def good(f, W):
    assert f and all(W)
    bad = z * f.derivative()
    for w in W:
        bad *= w
    return (f // f.gcd(pow(bad, f.degree(), f))).degree()


def angular_A(d, J, T):
    u = tuple(d[i - 1] for i in T)

    # Two first letters are z, the other five one. Correct for projectivization.
    def add(a, b):
        return tuple(x + y for x, y in zip(a, b))

    def degree(v):
        return sum(k * p for k, p in enumerate(v, 1))

    f, r, s = hook(u)
    X = []
    for i in J:
        l = tuple(-int(C[i - 1, t - 1]) for t in T)
        v = add(u, l)
        p = hook(l)[0] * f
        if not d[i - 1]:
            p -= hook(v)[0]
        X.append((p, 7 * D(p) - 2 * degree(v) * p))
    (a, b), (g, h) = X
    m, n = (sum(d[k] * B[i - 1, k] for k in range(8)) for i in J)
    w = int(m) * b * g + int(n) * h * a
    return good(7 * D(f) - 2 * degree(u) * f, [a, g, w, f, r, s, z - 1])


def check_A():
    for J, T, words in [
        (
            (1, 2),
            (8, 7, 6, 5, 4, 3),
            ["7" * m for m in range(1, 7)] + ["78"] + ["8" * m for m in range(2, 31)],
        ),
        ((2, 8), (7, 6, 5, 4, 3, 1), ["6", "11"]),
    ]:
        L = []
        for w in words:
            d = tuple(w.count(str(i)) for i in range(1, 9))
            L.append(angular_A(d, J, T))
        assert min(L) > 0
        print("A6 direct", L)


# Spin, one direction on every vector letter. Exponents are doubled.
@lru_cache(None)
def spin(a, b, c):
    # Positive spin, negative spin, vector
    u = [2 * (5 - i) + a + b + 2 * c * int(i == 0) for i in range(5)] + [a - b]

    def det(I):
        S = R.zero()
        for sign in (1, -1):
            V = [
                [j**k * z ** (24 + j) + sign * (-j) ** k * z ** (24 - j) for k in I]
                for j in u
            ]
            S += matrix(R, V).det()
        return S

    return det((0, 1, 2, 3, 4, 5)), 5 * det((0, 1, 2, 3, 4, 7)) - 7 * det(
        (0, 1, 2, 3, 5, 6)
    )


def check_D():
    r, b = spin(0, 0, 0)
    L = []
    for m in range(1, 11):
        f, c = spin(m, 0, 0)
        X = f * spin(0, 1, 0)[0] - r * spin(m, 1, 0)[0]
        Y = f * spin(0, 0, 1)[0] - r * spin(m, 0, 1)[0]
        U = 5 * D(X) * Y * r + 3 * D(Y) * X * r - 16 * D(r) * X * Y
        count = good(D(f) * r - D(r) * f, [f, r, X, Y, c * r - b * f, U])
        L.append(count)
    assert all(L)
    print("D6 direct", L)


def small():
    H = (7, 11, 14, 21, 17, 13, 9, 5)
    S = []

    def walk(p, h):
        k = len(p)
        if k < 8:
            for i in range(h // H[k] + 1):
                walk(p + (i,), h - i * H[k])
        elif any(p[k] for k in (0, 2, 3, 4, 5, 6)):
            a = B * vector(p)
            if a[1] != 2 * a[7]:
                S.append("".join(str(k + 1) * i for k, i in enumerate(p)))

    walk((), 19)
    assert set(S) == set("1 11 12 17 118 188 3 38 5 6 78 788".split())
    for w in S:
        if w in ["6", "78", "1", "11"]:
            continue
        a = B * vector([w.count(str(k)) for k in range(1, 9)])
        c = 1 if w in ["3", "17", "118", "188"] else 7
        i, j = 0, c
        assert (
            abs(a[i] / a[j]) not in (1, 2, QQ(1) / 2, QQ(2) / 3, QQ(1) / 3)
            and a[1] / a[7] != 2
        )
        norm = []
        total = 0
        for b, d, n in [(1, 7, 69120), (i, j, 69120 if c == 1 else 15120)]:
            v = vector([a[d] * (k == b) - a[b] * (k == d) for k in range(8)])
            v = v / gcd(list(map(ZZ, v)))
            norm.append(v * B * v)
            total += 2 * (a[b] + a[d]) * n
        assert norm[0] != norm[1] and total > 2626560
    print("A6 short list", sorted(S))


if __name__ == "__main__":
    small()
    check_A()
    check_D()
