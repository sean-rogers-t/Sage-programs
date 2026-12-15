"""D5 local branch check by scalar diagonal displacement, exactly mod 101."""

from math import factorial

from sage.all import GF, PolynomialRing, matrix

K = GF(101)
P = PolynomialRing(K, ["s", "t"])
s, t = P.gens()
rho = [8, 6, 4, 2, 0]
twice_shifted = [23, 17, 11, 7, 1]


def cut(f):
    return P({tuple(ex): coef for ex, coef in f.dict().items() if sum(ex) <= 3})


def recip(f):
    c = f.constant_coefficient()
    x = 1 - f / c
    return cut((1 + x + x * x + x**3) / c)


def determinant(es, u, v, odd=0, last=2):
    # u,v square roots of the planar vector letters.
    # Expand by the two planar rows to avoid division in the jet ring.
    def row(z, w):
        return [
            sum(
                (z**e + (-1) ** (j + odd) * z ** (-e))
                * (K(e) / 2) ** j
                * w**j
                / factorial(j)
                for j in range(4)
            )
            for e in es
        ]

    def tail(i):
        j = 2 * i + odd
        return [2 * (K(e) / 2) ** j / factorial(j) for e in es]

    a, b = row(u, s), row(v, t)
    c = [tail(i) for i in [0, 1, last]]
    out = P.zero()
    for i in range(5):
        for j in range(i + 1, 5):
            minor = matrix(K, [[r[q] for q in range(5) if q not in [i, j]] for r in c])
            out += (-1) ** (i + j + 1) * (a[i] * b[j] - a[j] * b[i]) * minor.det()
    return cut(out)


def search():
    for i in range(2, 50):
        for j in range(2, 50):
            u, v = K(i), K(j)
            den = determinant(rho, u, v)
            if not den.constant_coefficient():
                continue
            inv = recip(den)
            f = cut(determinant(twice_shifted, u, v) * inv)
            a, b, c = 2 * f[2, 0], f[1, 1], 2 * f[0, 2]
            if not a or not b or a * c != b * b:
                continue
            n = -b / a
            if not sum(f[l, 3 - l] * n**l for l in range(4)):
                continue
            if not n * f[1, 0] + f[0, 1]:
                continue
            h = cut(
                2
                * (
                    determinant(twice_shifted, u, v, last=3)
                    - f * determinant(rho, u, v, last=3)
                )
                * inv
            )
            T = cut(determinant(twice_shifted, u, v, odd=1) * inv)
            H = h[0, 0]
            if not H or not T[0, 0]:
                continue
            D = lambda g: n * g[1, 0] + g[0, 1]
            predicted = 2 * (D(T) - 3 * T[0, 0] * D(h) / H) / H**3
            if predicted:
                return i, j, f, h, T, predicted
    raise ArithmeticError("No modular fold found")


def cubic(f, h, T, sgn):
    # Set all three tail log coordinates to w and their gradients to z.
    # Then solve the first planar and one tail output equation successively.
    # The free planar displacement may be held zero: its critical displacement
    # is O(z^2) by symmetry, hence changes the output only in degree >=4.
    U = PolynomialRing(K, "z")
    z = U.gen()
    w = z / h[0, 0]
    w -= sgn * T[0, 0] * w**2 / h[0, 0]

    def planar(j):
        key = (1 - j, j)
        return K(3) / 2 * h[key] * w**2 + sgn * T[key] * w**3

    dx = -planar(0) / (2 * f[2, 0])
    return (planar(1) + f[1, 1] * dx)[3]


if __name__ == "__main__":
    i, j, f, h, T, pred = search()
    c, d = [cubic(f, h, T, e) for e in (1, -1)]
    assert c - d == pred != 0
    print(
        "D5 mod 101, square roots",
        i,
        j,
        "opposite cubic terms",
        c,
        d,
        "difference",
        pred,
    )
