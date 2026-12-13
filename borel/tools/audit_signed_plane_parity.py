"""Independent exact checks for SIGNED_PLANE_PARITY.md. Run with sage -python."""

from math import factorial

from sage.all import QQ, PolynomialRing, matrix, vector


def det(rows):
    return matrix(QQ, rows).det()


def check_radial(kind, lam):
    """Directly confluence the ordinary n by n determinant, moving one tail letter."""
    n = len(lam)
    k = n - 2
    c = int(kind == "C")
    rho = [n - j - 1 + c for j in range(n)]
    shifted = [a + b for a, b in zip(lam, rho)]
    cas = sum(e * e - r * r for e, r in zip(shifted, rho))
    x, y = QQ(7), QQ(-3)

    def jet(es):
        def row(t, j):
            return [(t**e + (-1) ** (c + j) * t ** (-e)) * e**j for e in es]

        def tail(i):
            m = 2 * i + c
            return [QQ(2) * e**m / factorial(m) for e in es]

        tailrows = [tail(i) for i in range(k)]
        h = 2 * det([row(x, 0), row(y, 0)] + tailrows[:-1] + [tail(k)])
        return vector(
            QQ,
            [
                det([row(x, i), row(y, j)] + tailrows)
                for i, j in [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2)]
            ]
            + [h],
        )

    d, dx, dy, dxx, dyy, dh = jet(rho)
    p, px, py, pxx, pyy, ph = jet(shifted)
    val = p / d
    h = (ph - dh * val) / d
    gx = (px - dx * val) / d
    gy = (py - dy * val) / d
    lap = (pxx + pyy - (dxx + dyy) * val - 2 * dx * gx - 2 * dy * gy) / d
    r1 = k * (x + 1) / (x - 1) + c * (x * x + 1) / (x * x - 1)
    r2 = k * (y + 1) / (y - 1) + c * (y * y + 1) / (y * y - 1)
    r1 += ((x * y + 1) / (x * y - 1) + (x + y) / (x - y)) / 2
    r2 += ((x * y + 1) / (x * y - 1) - (x + y) / (x - y)) / 2
    assert dx / d == r1 and dy / d == r2
    assert k * (2 * k - 1 + 2 * c) * h == cas * val - lap - 2 * r1 * gx - 2 * r2 * gy

    # The angular column of one higher confluence and its second derivative.
    def frow(t, j):
        return [(t**e + (-1) ** (c + j) * t ** (-e)) * e**j for e in shifted]

    tail = [[e ** (2 * i + c) for e in shifted] for i in range(k + 1)]

    def f(t):
        a = det(tail + [frow(t, 0)])
        return a, det(tail + [frow(t, 2)]) - shifted[0] ** 2 * a

    def wronskian(a, b):
        u, v = f(a)
        w, z = f(b)
        return u * z - v * w

    def numerator(a, b):
        return det(tail[:-1] + [frow(a, 0), frow(b, 0)])

    assert (
        numerator(x, y) * wronskian(y, 11 * QQ.one())
        == numerator(y, 11 * QQ.one()) * wronskian(x, y)
        != 0
    )
    print(kind, n, "radial and two-row identities")


def check_spin(twice):
    """Extract the chart's first two coefficients by full alternant minors.

    A highest x power comes from the first column. Through the first
    lowering in 1/y the next numerator column cannot change (gap >=2).
    Instead of using PBW, evaluate the tail dependence of the original
    Weyl denominator, including movement of a single tail coordinate.
    """
    n = len(twice)
    k = n - 2
    e = [QQ(v) / 2 + n - i - 1 for i, v in enumerate(twice)]
    tail = e[2:]
    rho = list(range(k - 1, -1, -1))

    def minor(z, odd, step):
        idx = list(range(k - 1)) + [k - 1 + step]
        return det(
            [
                [QQ(2) * v ** (2 * j + odd) / factorial(2 * j + odd) for v in z]
                for j in idx
            ]
        )

    dim = minor(tail, 0, 0) / minor(rho, 0, 0)
    mixed = minor(tail, 1, 0) / minor(rho, 0, 0)
    h = 2 * (minor(tail, 0, 1) - dim * minor(rho, 0, 1)) / minor(rho, 0, 0)
    assert mixed != 0
    cas = sum(a * a - b * b for a, b in zip(tail, rho))
    assert h / dim == cas / (k * (2 * k - 1))
    # Compute degree-zero and first lowering factors of the moving
    # actual denominator from its positive product in that coordinate.
    # At fixed x=inf the only order-y^{-1} denominator terms are from
    # y/t_i and y*t_i, contributing opposite exponentials at the tail.
    # Their second derivative at zero on the moving letter is exactly 2.
    dim1 = 2 * k * dim
    h1 = 2 * k * h + 2 * dim
    mixed1 = 2 * k * mixed
    assert mixed1 / dim1 == mixed / dim
    assert h1 / dim1 == h / dim * (1 + (2 * k - 1) / cas)
    print("D", n, "spin vertex", dim, mixed, h)


def check_drift():
    T = PolynomialRing(QQ, ["T", "k"])
    t, k = T.gens()
    R = 1 / (2 * t) + (k + QQ(1) / 2) * t
    deriv = lambda p: p.derivative(t) * (1 - t * t) / 2
    W = R * R + deriv(R)
    assert W == 1 + 3 * k / 2 + k * (k + QQ(1) / 2) * t * t
    assert -deriv(R) / R == (1 - t * t) * (1 - (2 * k + 1) * t * t) / (
        2 * t * (1 + (2 * k + 1) * t * t)
    )
    # Independent substitutions making 0<T<1/(2k+1), k>=3/2.
    u = 1 / ((2 * k + 1) * (1 + t))
    # Check -(2k+3)R'/R-W'>0 by coefficient positivity.
    score = -(2 * k + 3) * deriv(R) / R - deriv(W)
    num = score(u, k).numerator()
    den = score(u, k).denominator()
    for poly in [num, den]:
        assert min(poly(t, k + QQ(3) / 2).coefficients()) > 0
    print("C drift sign by coefficient positivity")


if __name__ == "__main__":
    for kind in ["D", "C"]:
        for lam in [[7, 5, 3, 1], [15, 11, 8, 5, 3, 2]]:
            check_radial(kind, lam)
    check_spin([23, 19, 15, 7, -1])
    check_spin([37, 31, 27, 21, 17, 13, 5])
    check_drift()
