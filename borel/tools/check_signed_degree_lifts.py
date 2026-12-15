"""Exact degree recursion and independent type D spin checks. Run with sage -python."""

from functools import lru_cache
from math import comb, factorial

from sage.all import QQ, ZZ, PolynomialRing, matrix, vector


R = PolynomialRing(QQ, names=("x", "y"))
x, y = R.gens()
C = PolynomialRing(QQ, "c").fraction_field()
c = C.gen()
X = PolynomialRing(C, "X")
Y = PolynomialRing(X, "Y")


def rad_degree(f):
    if f.degree() <= 0:
        return 0
    return f.degree() - f.gcd(f.derivative()).degree()


@lru_cache(None)
def plane(f):
    """Euler number of the affine general level of a bivariate cubic."""
    d = int(f.total_degree())
    if d <= 1:
        return max(0, d)
    assert d in (2, 3)
    # Ensure a nonzero constant top coefficient along the projection.
    for a in range(d + 1):
        g = Y(f(X.gen() + a * Y.gen(), Y.gen())) - c
        if g.degree() == d:
            break
    assert g.degree() == d and g.leading_coefficient().degree() == 0
    disc = g.discriminant()
    answer = d - rad_degree(disc)
    if d == 3:
        answer -= rad_degree(disc.gcd(g.derivative().discriminant()))
    return answer


def potential(typ, shape, n, A, B, i, j):
    """Character on x repeated i times, y repeated j times, pinned elsewhere."""
    p, q, r = [
        A * 2**s + B * (-2)**s + i * x**s + j * y**s for s in (1, 2, 3)
    ]
    extra = int(typ == "B")
    if shape == "hook":
        return R(((p + extra) ** 3 - r) / 3)
    sign = 1 if shape.startswith("row") else -1
    second = (p**2 + sign * q) / 2
    if shape.endswith("2"):
        return R(second + extra * p)
    third = (p**3 + 3 * sign * p * q + 2 * r) / 6
    linear = -n - 1 - int(typ == "D") if sign == 1 else n - 1 - int(typ == "C")
    return R(third + extra * second + linear * p)


def chern(m, k):
    T = PolynomialRing(QQ, "t")
    t = T.gen()
    g = (1 + t) ** m
    for j in range(1, k + 1):
        g *= sum((-j * t) ** s for s in range(m - k + 1))
    return int(factorial(k) * g[m - k])


def pins(typ, shape, n, A, B):
    m = n - A - B
    k = 2 if shape.endswith("2") else 3

    def f(i, j):
        return potential(typ, shape, n, A, B, i, j)

    if not m:
        return 0
    one = max(0, int(f(m, 0).total_degree()))
    if m == 1:
        return one
    if m == 2 and k == 3:
        return plane(f(1, 1))
    value = chern(m, k) + (-1) ** (m - 1) * one
    if k == 3:
        # Each two-block partition contributes the two cycle structures.
        for i in range(1, m // 2 + 1):
            value += (
                (-1) ** (m - 2)
                * (comb(m, i) // (2 if i * 2 == m else 1))
                * (plane(f(i, m - i)) + one)
            )
    return value


def degree(typ, shape, n):
    return sum(
        (-1) ** (n - 1 + a + b)
        * comb(n, a)
        * comb(n - a, b)
        * 2 ** (n - a - b)
        * pins(typ, shape, n, a, b)
        for a in range(n + 1)
        for b in range(n - a + 1)
    )


def norm(typ, shape, n):
    if shape.startswith("row"):
        return (2 * int(shape[-1])) ** n
    if shape == "col2":
        correction = (
            2 * n * comb(n - 1, n // 2) if typ != "B" and n % 2 else 0
        )
        return 4**n - n * 2**n - correction
    if shape == "col3":
        value = 2**n * (3**n - n * 2**n + comb(n, 2))
        for m in range(1, n + 1):
            for a in range(n - m + 1):
                b = n - m - a
                s = 2 * (a - b)
                p = s + int(typ == "B")
                q = (
                    s * s // 2 - 2 * (a + b) + int(typ == "B") * s
                    + n - 1 - int(typ == "C")
                )
                if m == 1:
                    loss = int(q == 0)
                elif m == 2:
                    loss = int(p == 0 and q != 0)
                else:
                    loss = m * int((m - 1) * p * p == 2 * (m - 2) * q)
                value -= comb(n, m) * comb(n - m, a) * 2**m * loss
        return value
    assert shape == "hook"
    value = 6**n
    for h in range(1, n + 1, 2):
        count = comb(n, h) * comb(h, h // 2) * 2**h
        value -= count * 2 ** (n - h)
        if typ != "B" and (n - h) % 2 == 0:
            value -= 2 * count * comb(n - h, (n - h) // 2)
    return value


def check_euler():
    for n in (7, 9):
        for typ in ("B", "C", "D"):
            results = {}
            for shape in ("row2", "col2", "row3", "hook", "col3"):
                value = degree(typ, shape, n)
                results[shape] = value
                assert value == norm(typ, shape, n)
            print("Vector degrees", typ, n, results, flush=True)


def chebyshev(x, n):
    """Return t^d+t^-d and derivatives in x=t+t^-1 for d=0,...,n."""
    p = [QQ(2), x]
    dp = [QQ(0), QQ(1)]
    for _ in range(2, n + 1):
        dp.append(p[-1] + x * dp[-1] - dp[-2])
        p.append(x * p[-1] - p[-2])
    return p, dp


def weyl_gradient(x, a, b):
    """Differentiate the D Weyl determinant quotient at distinct coordinates."""
    n = len(x)
    lam = [a] + [1] * b + [0] * (n - b - 1)
    rho = list(reversed(range(n)))
    data = [chebyshev(t, n + a - 1) for t in x]

    def det_gradient(powers):
        M = matrix(QQ, [[p[j] for j in powers] for p, dp in data])
        D = matrix(QQ, [[dp[j] for j in powers] for p, dp in data])
        return M.det(), vector(QQ, (D * M.inverse()).diagonal())

    top, first = det_gradient([u + v for u, v in zip(lam, rho)])
    bottom, second = det_gradient(rho)
    return top / bottom * (first - second)


def interpolate(samples, variable):
    return variable.parent().lagrange_polynomial(samples)


def check_spin(n, a, b):
    """Verify the escape order and coefficient by Weyl determinants alone.

    Put x=R*sigma+t*eta. The constant, linear and quadratic terms of the
    actual gradient in t determine the limiting tangential targets and
    the first nonvanishing sum term. Obtain them by exact interpolation.
    """
    k = a + b
    assert n % 2 and a % 2 == 0 and b % 2
    sigma = vector(QQ, [1] * (n // 2 + 1) + [-1] * (n // 2))
    eta = vector(QQ, [i**2 + 1 for i in range(n)])
    t = PolynomialRing(QQ, "t").gen()
    linear, quad = [], []
    for scale in range(2, k + 3):
        # Small displacements prevent clashes between opposite signs.
        points = [QQ(j) / (100 * n**2) for j in range(1, k + 2)]
        values = [weyl_gradient(scale * sigma + j * eta, a, b) for j in points]
        polys = [
            t.parent().lagrange_polynomial(
                [(j, g[i]) for j, g in zip(points, values)]
            )
            for i in range(n)
        ]
        assert all(f.degree() <= k - 1 and f[0] == 0 for f in polys)
        L = vector(QQ, [f[1] for f in polys])
        Q = vector(QQ, [f[2] for f in polys])
        assert sigma.dot_product(L) == 0
        linear.append((scale, eta.dot_product(L)))
        quad.append((scale, sigma.dot_product(Q)))
    L = interpolate(linear, t)
    Q = interpolate(quad, t)
    assert L.degree() == k - 2 and Q.degree() == k - 3
    assert 2 * Q == L.derivative()
    assert L[k - 2] + Q[k - 3] == QQ(k) / 2 * L[k - 2]
    print("Weyl check", n, (a, b), "radial leading coefficient", L[k - 2] + Q[k - 3])


def check_radial_algebra():
    S = PolynomialRing(QQ, names=("L", "M", "u", "b", "g", "d"))
    L, M, u, b, g, d = S.gens()
    n = L + M
    assert (
        (n - b) * ((L + u) * g + (M + u - 1) * d)
        - (n + u - 1) * ((L - b + 1) * g + (M - b) * d)
        == (u + b - 1) * ((M - 1) * g + L * d)
    )
    for n in range(3, 256, 2):
        assert bool(comb(n, n // 2) % 2) == ((n + 1) & n == 0)
    for m in range(2, 31):
        for b in range(m + 1):
            if comb(m, b) % 2 == 0:
                continue
            z = PolynomialRing(ZZ, "z").gen()
            f = (1 + z) ** (2 * (m - b) + 1) * (1 - z) ** (2 * b)
            assert all(f[j] != 0 for j in range(2 * m + 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_radial_algebra()
    for row in [(7, 2, 1), (15, 2, 3), (15, 4, 1)]:
        check_spin(*row)
    check_euler()
