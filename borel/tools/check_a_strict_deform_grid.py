"""Exact controls for A_STRICT_DEFORM_GRID.md. No network or output files."""

from fractions import Fraction
from itertools import combinations, permutations

import sympy as sp


def signed_count():
    # Signed-count identity on all allowed endpoint exponent pairs.
    pp, ss, rr, oo, one, two = sp.symbols("p s r o one two")
    n0 = oo + one + two
    ni = pp + ss + rr
    zero_degree = one + 2 * two
    pole_degree = 4 * pp + ss + 2 * rr
    # p + o vanishes when sheet counts, signed counts and degrees agree.
    assert sp.expand(
        2 * (pp + oo)
        - (pole_degree - zero_degree)
        - 2 * (n0 - ni)
        - (ss - one)
    ) == 0


def order(f, x, at):
    """Local order by reading the lowest terms in translated polynomials."""
    z = sp.Dummy("z")
    u = (1 / z) if at is sp.oo else at + z
    num, den = sp.cancel(f.subs(x, u)).as_numer_denom()
    return sp.Poly(num, z).terms()[-1][0][0] - sp.Poly(den, z).terms()[-1][0][0]


def covers():
    x, y = sp.symbols("x y", real=True)
    q = sp.Rational
    # A totally real degree-two cover realizes equality p = 0.
    t = x - 1 / x
    f, g = x - 1, 1 / x + 1
    assert sp.cancel(f - g - t) == -2
    assert sp.discriminant(sp.together(t - y).as_numer_denom()[0], x) == y**2 + 4
    assert [(order(f, x, a), order(g, x, a)) for a in (1, -1)] == [(1, 0), (0, 1)]
    assert [(-order(f, x, a), -order(g, x, a)) for a in (0, sp.oo)] == [(0, 1), (1, 0)]

    # A real cubic with real simple endpoint fibers but nonreal sheets elsewhere.
    # It satisfies affine difference and all unit and order conditions, with p=1.
    a, b, c = q(5, 6), q(5, 2), q(5, 4)
    f = -q(9, 25) * (x - a)**2 * (x - b)**2 / (x**2 * (x - 1))
    g = (x - c)**2 / x**2
    t = -q(9, 25) * (x - a) * (x - b) * (x - c) / (x * (x - 1))
    assert sp.cancel(f - g - t) == -q(1, 4)
    assert [(order(f, x, d), order(g, x, d)) for d in (a, b, c)] == [
        (2, 0), (2, 0), (0, 2)
    ]
    assert [(-order(f, x, d), -order(g, x, d)) for d in (0, 1, sp.oo)] == [
        (2, 2), (1, 0), (1, 0)
    ]
    assert sp.discriminant(sp.together(t - 1).as_numer_denom()[0], x) < 0


def exact_grid():
    # Reduced endpoint grid. Empty-cell test uses row and column equality,
    # checking all integral supports by the permutation decomposition.
    triples = list(permutations(range(3)))
    supports = set()
    for size in range(1, 7):
        for chosen in combinations(triples, size):
            cells = frozenset((i, row[i]) for row in chosen for i in range(3))
            if (2, 0) not in cells or (2, 1) in cells or (2, 2) in cells:
                continue
            assert not any((i, 0) in cells for i in (0, 1))
            if (1, 1) not in cells or (1, 2) not in cells:
                assert len(cells) == 3
            supports.add(cells)
    assert sorted(map(len, supports)) == [3, 3, 5]

    l = sp.symbols("l")
    assert sp.expand((l + 1) - 3) == l - 2
    assert sp.expand(3 * (l - 1) - (l + 1)) == 2 * (l - 2)
    # Strict average bound for two lines with smaller size >=3.
    assert 2 * Fraction(3 - 1, 3 + 1) == 1
    assert 3 * Fraction(2 - 1, 2 + 1) == 1

    # Relative scales permit arbitrary generic ratios, even with four slots.
    v, w, a, b, c, d = sp.symbols("v w a b c d")
    vector = (v * (c * w + d), c * w + d, -w * (a * v + b), -(a * v + b))
    assert sp.expand(sum(i * j for i, j in zip((a, b, c, d), vector))) == 0
    assert sp.cancel(vector[0] / vector[1]) == v
    assert sp.cancel(vector[2] / vector[3]) == w

    # The missing-weight contradiction as a polynomial identity.
    x1, x2, other, budget = sp.symbols("x1 x2 other A_1")
    exclusive = budget - other
    missed = x1 + x2 - budget - 1
    assert sp.expand(exclusive - missed - 1 - (budget - x1) - (budget - x2 - other)) == 0


if __name__ == "__main__":
    signed_count()
    covers()
    exact_grid()
    print("PASS: sign count, real and non-total covers, grid supports, budgets, ratios")
