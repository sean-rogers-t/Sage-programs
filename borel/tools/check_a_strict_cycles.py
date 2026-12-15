"""Cycle test via a truncated full matrix exponential with exact fractions."""
from fractions import Fraction
from itertools import combinations
from math import factorial, prod
from sympy import Matrix, symbols, diff, expand, zeros


def value(cycle, x):
    n = len(cycle)
    p = 0
    for k in range(1, n + 1):
        for J in combinations(range(n), k):
            p += (-1) ** (k - 1) * prod(
                x[cycle[j]] ** ((j - i - 1) % n + 1) / factorial((j - i - 1) % n + 1)
                for i, j in zip(J[-1:] + J[:-1], J)
            )
    return expand(p)


def paths(n):
    """Two equal-cost cycles. One vertex has two choices with opposite amplitudes."""
    B = zeros(n)
    for j in range(n - 3):
        B[j, j + 1] = 1
    B[n - 3, n - 2] = B[n - 3, n - 1] = B[n - 2, 0] = 1
    B[n - 1, 0] = -1
    assert B**n == zeros(n)
    return B


def verify(n):
    # Choose distinct displacements, conjugate by unequal powers of the
    # series parameter and give each edge additional weight one. Conjugation
    # cancels in every determinant coefficient, so it suffices to test B.
    B = paths(n)
    x = tuple(Fraction(j * j - 2 * j - 5) for j in range(1, n + 1))
    z = symbols("z")
    expcols = zeros(n)
    diag = Matrix.diag(*x)
    for k in range(n):
        expcols += z**k * B**k * diag**k / factorial(k)
    det = expand(expcols.det(method="berkowitz"))
    assert det.subs(z, 0) == 1
    assert all(det.coeff(z, k) == 0 for k in range(1, n - 1))
    expected = sum(
        sign * value(tuple(range(n - 2)) + (v,), x)
        for sign, v in [(1, n - 2), (-1, n - 1)]
    )
    assert expected and det.coeff(z, n - 1) == expected


def derivative(n):
    x = symbols("x:" + str(n))
    z = value(tuple(range(n)), x)
    assert expand(sum(diff(z, v) for v in x)) == 0
    for j, v in enumerate(x):
        without = lambda i: value(tuple(k for k in range(n) if k != i % n), x)
        assert expand(diff(z, v) - without(j - 1) + without(j)) == 0


if __name__ == "__main__":
    for n in range(4, 9):
        verify(n)
    for n in range(3, 7):
        derivative(n)
    print("Directed-cycle coefficients and contraction identities passed.")
