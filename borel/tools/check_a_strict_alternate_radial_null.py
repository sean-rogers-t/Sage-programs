"""Check the real null-residue and endpoint counting mechanisms.

The vector examples test the Lorentz and commutator steps independently
of any claim that the data come from marked families.
"""

from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def null_model(n, degenerate=False):
    c = list(range(1, 2 * n + 1))
    # Spinor polynomials of degree n-1 for a null vector of degree 2n-2.
    # In the second case infinity is a common zero of the differential.
    d = n - 1 - int(degenerate)
    rows = []
    for x in c:
        a, b = x**d + 1, x**d
        denominator = sp.prod(x - y for y in c if y != x)
        rows.append(
            [sp.Rational(z, denominator) for z in (a * a - b * b, 2 * a * b, a * a + b * b)]
        )
    V = sp.Matrix(rows)
    assert V.T * sp.ones(2 * n, 1) == sp.zeros(3, 1)
    gamma = V * sp.diag(1, 1, -1) * V.T
    assert not any(gamma.diagonal())
    H = sp.zeros(2 * n)
    Q = sp.zeros(2 * n)
    for i, x in enumerate(c):
        for j, y in enumerate(c):
            if i != j:
                H[i, j] = gamma[i, j] / (x - y) ** 2
                H[i, i] -= H[i, j]
                Q[i, j] = gamma[i, j] / (x - y)
    X = sp.diag(*c)
    assert X * H - H * X == Q
    assert Q * sp.ones(2 * n, 1) == sp.zeros(2 * n, 1)
    assert Q * sp.Matrix(c) == sp.zeros(2 * n, 1)
    T = DomainMatrix.from_Matrix(H).nullspace().transpose().to_Matrix()
    assert (T.T * Q * T).is_zero_matrix
    rank = len(DomainMatrix.from_Matrix(Q).rref()[1])
    if not degenerate:
        assert rank == 2 * n - 2
        assert T.cols <= n + 1
    else:
        assert rank < 2 * n - 2
    return (2 * n - rank, T.cols)


def check_endpoints():
    # Four simple infinity places and one singleton spoke group.
    accepted = {}
    for d in (2, 3):
        profiles = [
            z
            for z in product(range(3), repeat=d)
            if (not any(z) or min(z) >= 1)
            and z.count(2) <= 1 and z.count(1) < d
        ]
        possible = []
        for zeros in product(profiles, repeat=4):
            degrees = [sum(row) for row in zip(*zeros)]
            if max(degrees) <= 6 and min(degrees) >= 4 and sum(degrees) == 6 * d - 2:
                possible.append(zeros)
                assert all(row.count(1) == 2 for row in zeros)
                assert all(col.count(1) >= 2 for col in zip(*zeros))
        accepted[d] = len(possible)
    assert not accepted[2] and accepted[3] > 0
    print("Four-place order profiles before combining spokes:", accepted)


if __name__ == "__main__":
    for n in range(3, 9):
        print(n, "nullities (Q,H), regular and degenerate:",
              null_model(n), null_model(n, degenerate=True))
    check_endpoints()
