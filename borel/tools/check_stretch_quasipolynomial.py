"""Exact checks for STRETCH_QUASIPOLYNOMIAL.md. Python + SymPy."""
from fractions import Fraction as F
from itertools import product
from math import gcd
import sympy as s


def a2():
    m = s.Symbol("m")
    via_strata = 6 * (m * (m - 1) - (m - 1))
    # Shoelace on the root-lattice hexagon, with side m-1.
    v = [(1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1), (1, 0)]
    via_poly = (m - 1) ** 2 * sum(
        a * d - b * c for (a, b), (c, d) in zip(v, v[1:] + v[:1])
    )
    assert s.expand(via_strata - via_poly) == 0


def degree_stretch(m, a, b, alternant=False):
    # Actual torus. For the fixed alternant take m=1 and omit the
    # denominator corrections.
    e = 0 if alternant else 1
    H1 = m * F(3 * a + b + 6, 4) - e * F(3, 2)
    H2 = m * F(a + b + 4, 2) - 2 * e
    H3 = m * F(a + 3 * b + 6, 4) - e * F(3, 2)
    G = lambda x: (m * x) ** 2 + 3 * m * x * (m - e) + 2 * m * m - 3 * m * e + e * e
    G2 = (m * (a + 1) - e) * (m * (b + 1) - e)
    # Top six, top end faces and six lower poles, indexed in root units.
    return 4 * (
        4 * H1 * G(b) + 4 * H3 * G(a) + 6 * H2 * G2 + 6 * (H2 - m) * m**2 * a * b
    )


def degree_a3(A, B, C):
    # Independent isolated-facet formula A3_REGULAR_DEGREES.md.
    H1 = F(3 * A + 2 * B + C - 6, 4)
    H3 = F(A + 2 * B + 3 * C - 6, 4)
    H2 = F(A + 2 * B + C - 4, 2)

    def end(A, B, C, H):
        g = gcd(A, B)
        t = gcd(g, C)
        l = 3 * (A + B - 2 * g + 1)
        T = 4 * (t - 1) * (t - 2) + 6 * (t - 1) * (g - t)
        U = (A - 1) ** 2 + 4 * (A - 1) * (B - 1) + (B - 1) ** 2
        return H * U - (
            l * (g - t) * min(H, C)
            + (4 * (g - 1) * (g - 2) - T) * min(H, F(3 * C, 2))
            + (l * (t - 1) + T) * H
        )

    g, f, t = gcd(A, B), gcd(B, C), gcd(A, B, C)
    E = (A - g) * (C - f) * min(H2, B)
    E += (g - t) * (C - f) * min(H2, B + C) + (A - g) * (f - t) * min(H2, B + A)
    E += (g - t) * (f - t) * min(H2, A + B + C)
    E += ((A - 1) * (C - 1) - (A - t) * (C - t)) * H2
    return 4 * (
        4 * end(A, B, C, H3)
        + 4 * end(C, B, A, H1)
        + 6 * (2 * (A - 1) * (C - 1) * H2 - E)
    )


def a3():
    m = s.Symbol("m")
    for a, b in product(range(1, 6), repeat=2):
        p = s.Poly(degree_stretch(m, a, b), m)
        assert p.degree() == 3 and p.LC() == degree_stretch(1, a, b, True)
        for t in range(2, 9):
            assert p.eval(t) == degree_a3(t * (a + 1), t, t * (b + 1))
    print("A2 and 175 singular-residual A3 degree checks passed.")


def mixed():
    # Compare (7) to lifting the exact monomial branch
    # y1**k1 y2**k2 = const, summing source orders.
    ncases = 0
    for m in range(1, 8):
        for u, v in [
            ((1, 0), (0, 1)),
            ((2, 0), (0, 3)),
            ((1, 2), (3, 6)),
            ((2, 4), (0, 0)),
        ]:
            d = len(
                {
                    tuple((a * i + b * j) % m for i, j in zip(u, v))
                    for a, b in product(range(m), repeat=2)
                }
            )
            # Enumerate k with K integral on the order sublattice using
            # dot products of a source character with u and v, plus multiples of m.
            for f, g in product(range(-1, 2), repeat=2):
                a = (f * u[0] + g * u[1]) % m - 2 * m
                b = (f * v[0] + g * v[1]) % m
                for k in (b, b + m):
                    # Work in one connected normalized Kummer chart. Determine its zero ray and
                    # character degree on the orbit by finite enumeration.
                    h = gcd(-a, k)
                    i, j = k // h, -a // h
                    valid = lambda x, y: all(
                        (x * p + y * q) % m == 0 for p, q in zip(u, v)
                    )
                    while not valid(i, j):
                        i += k // h
                        j += -a // h
                    vals = [
                        (a * x + k * y) // m
                        for x, y in product(range(m + 1), repeat=2)
                        if valid(x, y)
                    ]
                    deg = gcd(*vals)
                    direct = tuple(
                        (m * m // d) * deg * (i * p + j * q) // m for p, q in zip(u, v)
                    )
                    assert direct == tuple(k * p - a * q for p, q in zip(u, v))
                    ncases += 1
    print(ncases, "Kummer corner checks passed, including zero order.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    a2()
    a3()
    mixed()
