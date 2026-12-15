"""Exact mixed-ridge separation and SL4 lifted return checks.

Run with sage -python. All tests are independent of the general arguments.
"""

from itertools import combinations, permutations
from math import comb, gcd

from sage.all import PolynomialRing, QQ, ZZ, matrix, prod, vector


def e(x, k):
    return sum(prod(v) for v in combinations(x, k))


def ridge(q, s):
    """Eliminate a generic-looking rational angular fiber in the ratio torus."""
    n, k = q + 2, s + 1
    d = gcd(n, k)
    a, b = k // d, (n - k) // d
    R = PolynomialRing(QQ, "x", q)
    x = list(R.gens()[:-1]) + [R.one()]
    u = R.gens()[-1]
    # Log derivatives by differentiating the generating product before
    # passing to the ratio chart.
    F = [t * e(x[:i] + x[i + 1 :], s - 1) for i, t in enumerate(x)]
    coeff = [1, 5, 19, 47, 101, 211]
    I = R.ideal(
        [F[i] - coeff[i] * F[0] for i in range(1, q)] + [u * F[0] * prod(x) - 1]
    )
    degree = sum((-1) ** j * comb(q, j) * (s - j) ** (q - 1) for j in range(s))
    assert I.vector_space_dimension() == degree
    basis = list(I.normal_basis())

    def action(f):
        rows = []
        for h in basis:
            v = I.reduce(h * f)
            rows.append([v.monomial_coefficient(t) for t in basis])
        return matrix(QQ, rows)

    sep = (
        action(e(x, s - 1)) ** a
        * action(e(x, s + 1)) ** b
        * action(prod(x)).inverse() ** a
    )
    poly = sep.charpoly()
    assert poly.degree() == degree and poly[0] and poly.is_squarefree()
    print("Exterior", n, k, "distinct nonzero ridge coefficients", degree, flush=True)


def small_middle():
    # Work in additive logarithms divided by 2*pi*i on determinant-one tori.
    # Convert all permutations on four original coordinates to matrices on
    # (x,y,z) and test conjugation of the three affine generator lifts.
    to_four = matrix(ZZ, [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -1]])
    to_three = matrix(ZZ, [[1, 1, 0, 0], [1, 0, 1, 0], [1, 0, 0, 1]])
    A = to_three * to_four
    assert abs(A.det()) == 2 and all(sum(c) % 2 == 0 for c in A.columns())
    effective, lifted = set(), set()
    for w in permutations(range(4)):
        M = to_three * to_four.matrix_from_rows(w) * A.inverse()
        assert M * M.transpose() == 1 and abs(prod(sum(c) for c in M.columns())) == 1
        images = []
        for col in M.columns():
            # Lift of a flip translates by half its coordinate vector.
            # The translation discrepancy is measured in the quotient by
            # the determinant-one source lattice A ZZ^3.
            j = next(i for i, a in enumerate(col) if a)
            axis = vector(ZZ, [int(i == j) for i in range(3)])
            discrepancy = (col - axis) / 2
            assert all(a in ZZ for a in discrepancy)
            sign = int(any(a not in ZZ for a in A.inverse() * discrepancy))
            images.append((j, sign))
        effective.add(tuple(j for j, _ in images))
        lifted.add(tuple(images))
    assert len(effective) == 6 and len(lifted) == 24
    print("SL4 return image orders", len(effective), len(lifted), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    small_middle()
    for row in [(4, 2), (5, 2), (6, 2)]:
        ridge(*row)
