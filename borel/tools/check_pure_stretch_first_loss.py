"""Independent checks for PURE_STRETCH_FIRST_LOSS.md.

Use ordinary Python for the rank-two local comparison.
Use sage -python with --graphs for direct finite-field graph intersections.
"""

from collections import Counter
from itertools import product
import sys


def chamber_local():
    # For these rank-two lists each independent pair has determinant
    # one or two. All intersections are on the (2s)-torsion grid.
    for family, roots in [
        ("A1^2", [(1, 0), (0, 1)]),
        ("A2", [(1, 0), (0, 1), (1, 1)]),
        ("B2", [(1, 0), (0, 1), (1, 1), (2, 1)]),
    ]:
        for s in range(2, 38):
            mult = Counter(
                sum(
                    (a * x + b * y) % 2 == 0 and (a * x + b * y) % (2 * s) != 0
                    for a, b in roots
                )
                for x, y in product(range(2 * s), repeat=2)
            )
            polar = sum((b - 1) * c for b, c in mult.items() if b >= 2)
            base = sum((b - 1) ** 2 * c for b, c in mult.items() if b >= 2)
            volume = (
                sum(abs(a * d - b * c) for a, b in roots for c, d in roots)
                * (s - 1) ** 2
            )
            assert polar + base == volume
            assert (
                base
                == {
                    "A1^2": (s - 1) ** 2,
                    "A2": (s - 1) * (4 * s - 5),
                    "B2": 10 * s * s - 22 * s + 12 + int(s % 2 == 0),
                }[family]
            )
        print(f"{family} local lengths and polar counts passed, s=2,...,37")


class Rows:
    # Coefficients chosen by integer recurrence to avoid library RNG dependence.
    def __init__(self):
        self.state = 103

    def __call__(self, xs):
        ans = 0
        for x in xs:
            self.state = (16807 * self.state) % 2147483647
            ans += self.state * x
        return ans


def transverse_length(eq, den):
    from sage.all import matrix

    R = den.parent()
    t = R.gens()[-1]
    rows = eq + [t * den - 1]
    I = R.ideal(rows)
    assert I.dimension() == 0
    d = I.vector_space_dimension()
    J = matrix([[p.derivative(y) for y in R.gens()] for p in rows]).det()
    assert (I + R.ideal(J)).is_one()
    return int(d)


def graph_four():
    from sage.all import GF, PolynomialRing

    K = GF(65537)
    R = PolynomialRing(K, names="x,y,z,t,h", order="degrevlex")
    x, y, z, t, _ = R.gens()
    den = x * y * z * t
    pts = [(0, 0), (0, 1), (1, 0), (1, 1), (1, 2), (2, 1), (2, 2)]
    H = [x**u * y**v * z**w * t**a for u, v in pts for w, a in pts]
    rand = Rows()
    for b, expected in [(1, [24, 96, 216, 216, 216]), (2, [30, 102, 216, 216, 216])]:
        f = (1 - x) * (1 - y) * (1 - b * x * y) * (1 - z) * (1 - t) * (1 - z * t)
        D = [a * f.derivative(a) - f for a in (x, y, z, t)] + [den]
        dims = []
        for j in range(5):
            eq = [rand(H) for _ in range(j)] + [rand(D) for _ in range(4 - j)]
            dims.append(transverse_length(eq, den))
        assert dims == expected
        print("rank-four product", b, dims)


def sharp():
    from sage.all import GF, PolynomialRing, prod

    R = PolynomialRing(GF(65537), names="x,y,z,t")
    x, y, z, _ = R.gens()
    den = x**3 * y**3 * z**2
    P = prod(1 + e for e in [x, y, z, x * y, y * z, x * y * z])
    mons = [1, x**2, (x * y) ** 2, (x * y * z) ** 2]
    f = P * sum(mons)
    g = [a * f.derivative(a) - m * f for a, m in zip([x, y, z], [3, 3, 2])]
    big = [u * v for u in mons for v in [P] + [a * P.derivative(a) for a in (x, y, z)]]
    rand = Rows()
    dims = [
        transverse_length([rand(S + [den]) for _ in range(3)], x * y * z)
        for S in [g, big]
    ]
    assert dims == [194, 278]
    print("A3 labels 3,1,1 actual and enlarged", dims)


if __name__ == "__main__":
    chamber_local()
    if "--graphs" in sys.argv:
        graph_four()
        sharp()
