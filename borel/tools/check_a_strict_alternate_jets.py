"""Independent exact checks for A_STRICT_ALTERNATE_JETS.md."""

from itertools import combinations, combinations_with_replacement
from math import factorial

import sympy as sp


def alternant_jets(B, columns, xs, order):
    """Direct multilinear expansion, one Taylor column for each derivative."""
    n = len(columns)
    powers = [sp.eye(n)]
    for degree in range(1, order + 1):
        powers.append(B * powers[-1])
    jets = []
    for degree in range(order + 1):
        jet = 0
        for choices in combinations_with_replacement(range(n), degree):
            orders = [choices.count(i) for i in range(n)]
            columns_at_orders = sp.Matrix.hstack(
                *(powers[d] * col for d, col in zip(orders, columns))
            )
            jet += columns_at_orders.det() * sp.prod(
                x**d / factorial(d) for d, x in zip(orders, xs)
            )
        jets.append(jet)
    return jets


def check_cubic(lam, u, h):
    """Check all pure, repeated and squarefree Taylor coefficients."""
    n = len(lam)
    assert sum(lam) == 0 and u * lam == sp.zeros(n, 1)
    assert u == -u.T and lam.dot(h) == 0
    xs = sp.symbols(f"x0:{n}")
    diag = sp.diag(*lam)
    # The first n-1 basis vectors and their negative sum span V_0.
    coords = sp.eye(n)
    coords[:, -1] = sp.Matrix([-1] * (n - 1) + [0])
    B = (coords * u * diag + sp.eye(n)[:, -1] * lam.T)
    B[:, -1] = coords * h
    jets = alternant_jets(B, coords.columnspace() + [coords[:, -1]], xs, 3)
    s = [a * x for a, x in zip(lam, xs)]
    assert jets[:3] == [0, sum(s), 0]
    m = u * diag * u
    pairs = sum(
        (m[i, i] + h[i] - m[i, j] - h[j]) / lam[i] * s[i]**2 * s[j]
        for i in range(n)
        for j in range(n)
    )
    triples = 2 * sum(
        (u[i, j] + u[j, k] + u[k, i])**2 * s[i] * s[j] * s[k]
        for i, j, k in combinations(range(n), 3)
    )
    assert (2 * jets[3] - pairs - triples).expand() == 0
    return B, jets


def check_exception():
    """A nilpotent rank-three example with one zero normal entry."""
    n = 5
    xs = sp.symbols("x0:5")
    e = [sp.eye(n)[:, i] for i in range(n)]
    columns = e[:3] + [-sum(e[:3], sp.zeros(n, 1)), e[4]]
    B = sp.Matrix.hstack(e[3], 2 * e[3], 3 * e[3], e[4], 2 * e[0] - e[1])
    assert B.rank() == 3 and B**4 == sp.zeros(n)
    jets = alternant_jets(B, columns, xs, 4)
    assert jets[:4] == [0, xs[0] + 2 * xs[1] + 3 * xs[2] - 6 * xs[3], 0, 0]
    assert jets[4] != 0
    print("Zero-entry quartic:", jets[4].factor())


if __name__ == "__main__":
    lam = sp.Matrix([1, 2, 4, 8, -15])
    a = sp.Matrix([2, -1, 0, 0, 0])
    b = sp.Matrix([0, 0, 2, -1, 0])
    c = sp.Matrix([15, 0, 0, 0, 1])
    ones = sp.ones(5, 1)
    # Nilpotence is not needed for the cubic expansion itself.
    for d in [a, b, c]:
        nontrivial = check_cubic(lam, a * b.T - b * a.T, d)
        assert nontrivial[1][3] != 0
        B, linear = check_cubic(lam, d * ones.T - ones * d.T, ones)
        assert B.rank() == 1 and B**2 == sp.zeros(5) and linear[3] == 0
    print("All cubic coefficients checked for six rational inputs.")
    check_exception()
