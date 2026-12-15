"""Local exact tests for A_STRICT_DEFORM_MOMENTS_REVIEW.md.

The formal Q test realizes only its two linear moments and the off-diagonal
sums. No assertion that an isolated competing family exists is intended.
"""

from itertools import combinations

import sympy as sy


def product_check():
    n = 5
    o = 4
    b = sy.Matrix(n, n, sy.symbols("b0:25"))
    f = sy.Matrix(sy.symbols("f0:4"))
    e, delta = sy.symbols("e Delta")
    d = sy.diag(*(e * f), delta)
    a = b[:o, :o]
    r = a * (a * sy.diag(*f) - sy.diag(*f) * a)
    full = b * (b * d - d * b)
    # Differentiate the actual evaluation in column o by the quotient rule.
    diff = b**2 * sy.diag(0, 0, 0, 0, 1) - b * sy.diag(0, 0, 0, 0, 1) * b
    q = sy.Matrix(o, o, lambda i, j: b[o, i] * b[i, j] * b[j, o])
    for i in range(o):
        d_pair = diff[o, i] * b[i, o] + b[o, i] * diff[i, o]
        assert sy.expand(sum(q[i, :]) - d_pair - b[o, o] * b[o, i] * b[i, o]) == 0
        incoming = sum((f[i] - f[j]) * q[j, i] for j in range(o))
        correction = (e * f[i] - delta) * b[o, o] * b[o, i] * b[i, o]
        assert sy.expand(e * incoming - full[o, i] * b[i, o] + correction) == 0
        assert q[i, i] != 0
        for j in range(o):
            tmp = (e * r[j, i] - full[j, i]) * b[i, j]
            assert sy.expand(tmp - (delta - e * f[i]) * q[i, j]) == 0


def moment_check(k):
    n = 6
    lam = sy.Matrix([7, 4, 2, -1, -3, -9])
    ones = sy.ones(n, 1)
    mass = lam.multiply_elementwise(lam)
    s = sum(mass)
    f = sy.Matrix([3, 3, -7, -7, 1, 1])
    f -= f.dot(mass) / s * ones
    v = lam.dot(f)
    assert v != 0 and f.dot(mass) == 0 and sum(lam) == 0
    delta = sy.Integer(-7)
    d = sy.diag(*(sy.Matrix([[-x, x], [x, -x]]) for x in (1, 4, 9)))
    a = (k**2 + 4 * lam.dot(d * lam) / s**2) / 3
    b = a * lam - 2 * d * lam / s
    assert sum(b) == 0 and f.dot(b) == a * v

    # Solve incoming equations and row sums from scratch. Diagonal entries
    # remain free until the row sum, and at least one actually contributes.
    q = sy.zeros(n)
    variables = []
    for i, j in combinations(range(n), 2):
        sym = -v * (lam[i] * b[j] + b[i] * lam[j] + a * lam[i] * lam[j]) / delta
        x = sy.Symbol(f"q{i}{j}")
        q[i, j] = x
        q[j, i] = sym - x
        variables.append(x)
    for i in range(n):
        q[i, i] = -sum(q[i, :])
    eq = q.T * f - sy.diag(*f) * q.T * ones
    result = next(iter(sy.linsolve(eq, *variables)))
    q = q.xreplace(dict(zip(variables, result))).subs(dict.fromkeys(variables, 0))
    assert q * ones == sy.zeros(n, 1)
    assert q.T * f == sy.diag(*f) * q.T * ones
    assert any(q[i, i] for i in range(n))
    skew = sy.Matrix(n, n, lambda i, j: (i - j) * (i + j + 1))
    e = skew + delta * q
    first = e * ones
    second = sy.Matrix([
        sum((f[i] + f[j]) * e[i, j] + (f[i] - f[j]) * e[j, i] for j in range(n))
        for i in range(n)
    ])
    assert first == skew * ones
    assert second == 2 * skew * f - v**2 * (3 * a * lam - 2 * d * lam / s)


if __name__ == "__main__":
    product_check()
    for k in (0, -5, 3):
        moment_check(k)
    print("PASS: full commutator, diagonal, incoming row and both skew corrections")
