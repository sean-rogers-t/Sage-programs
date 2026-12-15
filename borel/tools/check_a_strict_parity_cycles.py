"""Exact determinant and derivative controls for A_STRICT_PARITY_CYCLES.md."""

from __future__ import annotations

from itertools import product
from math import factorial, prod

import sympy as sp


def cycle(vertices):
    k = len(vertices)
    result = sp.S.Zero
    for mask in range(1, 1 << k):
        selected = [i for i in range(k) if mask & (1 << i)]
        gaps = [(i - selected[j - 1]) % k or k for j, i in enumerate(selected)]
        result += (-1) ** (len(gaps) - 1) * prod(
            vertices[i] ** g / factorial(g) for i, g in zip(selected, gaps)
        )
    return result


def remove(vertices, i):
    return vertices[:i] + vertices[i + 1 :]


def pair_positions(first):
    return ((first, 1), (first + 1, -1))


A, X, Y = pair_positions(0), pair_positions(2), pair_positions(5)
Z, W = 4, 7
coords = sp.symbols("x0:9")


def profile(z):
    """The parameter z is the cube root of delta; rho=1/3."""
    H = (coords[2] - coords[3]) * (coords[5] - coords[6])
    H += 2 * z**4 * sum(a * cycle((coords[i], coords[W])) for i, a in A)
    H -= 2 * z**5 * sum(
        a * b * c * cycle((coords[i], coords[j], coords[k], coords[Z], coords[W]))
        for (i, a), (j, b), (k, c) in product(A, X, Y)
    )
    return H.expand()


def matrix_coefficients(z):
    """Return the matrix coefficients in eps through order three.

    Use b=2, d=3. At epsilon=0 the off-diagonal matrix is strictly
    triangular, so the truncated exponential has constant determinant one.
    """
    B = [sp.zeros(9) for _ in range(4)]
    for (i, _), (j, b) in product(A, X):
        B[0][i, j] = b
    for (j, b), (k, c) in product(X, Y):
        B[0][j, k] = c
        B[3][k, j] = -b
    for k, _ in Y:
        B[0][k, Z] = -2 * z**5
    B[0][Z, W] = 1
    for i, a in A:
        B[3][W, i] = a
        B[0][i, W] = 2 * z**4

    I = sp.eye(9)
    even = [I[:, i] + I[:, i + 1] for i in (0, 2, 5)]
    odd = [I[:, i] - I[:, i + 1] for i in (0, 2, 5)]
    P = sp.Matrix.hstack(*even, I[:, Z], I[:, W], *odd, I[:, 8])
    L = P.inv()
    for M in B:
        N = L * M * P
        assert N.is_upper and not any(N.diagonal())
    # Shifted coordinates of a strict weight; the assignment among
    # the nine diagonal positions has no effect on the comparison.
    B[2] = P * sp.diag(10, 7, 4, 2, 0, -2, -4, -7, -10) * L
    return B


def determinant_value(z, point):
    """Use truncated matrix exponentials and Jacobi's formula, not cycles."""
    B = matrix_coefficients(z)
    null = sp.zeros(9)
    power = [sp.eye(9), null, null, null]
    cols = [sp.eye(9), null, null, null]
    scale = sp.eye(9)
    for degree in range(1, 40):
        power = [
            sum((power[j] * B[i - j] for j in range(i + 1)), sp.zeros(9))
            for i in range(4)
        ]
        if all(p.is_zero_matrix for p in power):
            break
        scale = scale * sp.diag(*point) / degree
        cols = [p + b * scale for p, b in zip(cols, power)]
    else:
        raise AssertionError("truncated matrix power did not vanish")
    assert cols[0].det() == 1 and cols[1].is_zero_matrix
    return sp.trace(cols[0].inv() * cols[3]) - sum(B[3][i, i] * x for i, x in enumerate(point))


def main():
    for k in range(2, 8):
        letters = coords[:k]
        C = cycle(letters)
        for i in range(k):
            derivative = sp.diff(C, letters[i])
            rhs = cycle(remove(letters, (i - 1) % k)) - cycle(remove(letters, i))
            assert (derivative - rhs).expand() == 0
    print("Checked every one-letter deletion for lengths 2 through 7.")

    z, t = sp.symbols("z t", nonzero=True)
    H = profile(z)
    for j in range(1, 6):
        assert sum(sp.diff(H, x, j) for x in coords).expand() == 0
    high = sp.Poly(H.coeff(z, 5), *coords).as_expr()
    derivatives = [sp.Poly(sp.diff(high, x), *coords) for x in coords]
    monomials = set().union(*(p.monoms() for p in derivatives))
    rank = sp.Matrix([[p.coeff_monomial(m) for m in monomials] for p in derivatives]).rank()
    assert rank >= 5
    print(f"All power sums vanish. Primary degree-five effective dimension = {rank}.")

    w = (coords[2] - coords[3]) * (coords[5] - coords[6])
    shifted = {coords[0]: coords[0] + t / z, coords[8]: coords[8] + t / z}
    assert H.subs(shifted).expand().subs(z, 0) == w.expand()
    normal = sp.diff(H, coords[0]) + sp.diff(H, coords[8])
    Q = (normal.subs(shifted) / z**3).expand().subs(z, 0)
    assert (Q - 2 * t + t**2 * w).expand() == 0
    assert sp.cancel(sp.diff(Q, t).subs(t, 1 / w)) == 0
    assert sp.cancel(Q.subs(t, 1 / w) - 1 / w) == 0
    print("Verified the widened profile and exact stationary identity.")

    point = (2, 3, 1, -1, -2, -3, 3, -1, 4)
    for v in [1, 2, -3, sp.Rational(1, 2)]:
        expected = H.subs(dict(zip(coords, point))).subs(z, v)
        assert determinant_value(v, point) == expected
    print("Checked four exact matrix-exponential determinant evaluations.")


if __name__ == "__main__":
    main()
