"""A_STRICT_DEFORM_OMITTED.md. Exact checks of the local identities."""

from itertools import permutations, product

import sympy as s


def commutator_and_trace():
    # Start with a full generator and compute its radial derivative directly
    # from a moving basis. The active principal submatrix is taken afterwards.
    matrix = s.Matrix([[1, 5, -3, 4], [-3, 5, 7, 0], [2, -3, 4, -9], [6, 1, -2, 8]])
    p, e = s.Rational(2, 5), s.Rational(4, 3)  # e represents epsilon^p
    w = s.diag(2, -1, 4, 8)
    hdot, edot = p * matrix, -matrix * w / e
    bdot = (hdot + matrix * edot - edot * matrix)[:3, :3]
    m = s.Matrix(3, 3, lambda i, j: (w[3, 3] - w[j, j]) * matrix[i, 3] * matrix[3, j] / (p * e))
    b, z = matrix[:3, :3], (s.eye(3) - w[:3, :3]) / (p * e)
    q, n = b * z, m - bdot / p
    assert q * b - b * q == b + n

    # Compare translated Euler jets with direct determinant derivatives.
    h = s.symbols("h")
    for direction in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 0), (1, 0, 3), (0, 2, 3)):
        x = s.diag(*direction)
        cols = s.eye(3) + h * b * x + h**2 * b**2 * x**2 / 2
        determinant = cols.det()
        directional = s.Integer(0)
        for j in range(3):
            copy = cols.copy()
            copy[:, j] = b * copy[:, j]
            directional += (z[j, j] + h * x[j, j]) * copy.det()
        rhs = h * s.trace(x * n) + h**2 * (
            s.trace(x**2 * (n * b + b * n)) / 2 - s.trace(x * b * x * n)
        )
        error = s.expand(determinant * (s.trace(q) - rhs) - directional)
        assert all(error.coeff(h, i) == 0 for i in range(3))


def path_product():
    a, b = s.symbols("a:3"), s.symbols("b:3")
    r = s.Matrix(3, 3, s.symbols("r:9"))
    m = s.Matrix(a) * s.Matrix(b).T
    c = m.multiply_elementwise(r.T)
    for i, j, k in permutations(range(3)):
        assert c[i, j] * c[j, i] == m[i, i] * m[j, j] * r[i, j] * r[j, i]
        assert c[i, j] * c[j, k] * c[k, i] == (
            m[i, i] * m[j, j] * m[k, k] * r[j, i] * r[k, j] * r[i, k]
        )
        assert c[i, j] * c[j, k] * r[i, k] * r[k, i] == (
            m[j, j] * c[i, k] * r[j, i] * r[k, j] * r[i, k]
        )

    # On a shortest cycle, two-step sign flips force length divisible by 4.
    # In a four-cycle, either all neighbors outside the opposite cluster
    # are forbidden as in the proof, or there is no nonzero adjacent sum.
    for t in product((-2, -1, 0, 1, 2), repeat=4):
        if any(t[i] + t[(i + 1) % 4] == 0 for i in range(4)):
            continue
        if t[0] + t[2] == t[1] + t[3] == 0:
            i = 0 if t[0] else 1
            assert t[i] != t[i + 2]


def euler_moments():
    u, v = s.symbols("u v", nonzero=True)
    h = (v - 1) * u / v
    beta = (v - 2) * h * u / (3 * v)
    z = s.Symbol("z")
    curve = 1 + v * z + h * v**2 * z**2 / (2 * u) + beta * v**3 * z**3 / (2 * u**2)
    defect = s.expand((1 + z) * curve.diff(z) - v * curve)
    assert all(s.cancel(defect.coeff(z, i)) == 0 for i in range(3))
    assert s.cancel(h**2 / (2 * (3 * beta - h**2)) - (1 - v) / 2) == 0
    x = s.Symbol("x")
    n = x + 7
    gap = s.Poly(n * (n**2 - 1) - 12 * (n - 2) * (n - 3), x)
    assert all(c > 0 for c in gap.all_coeffs())


if __name__ == "__main__":
    commutator_and_trace()
    path_product()
    euler_moments()
    print("PASS: active commutator, translated jets, arrow products, Euler moments and height")
