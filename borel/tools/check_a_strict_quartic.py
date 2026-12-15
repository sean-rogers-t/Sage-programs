"""Check A_STRICT_QUARTIC.md by exact interpolation of the determinant.

Truncate each exponential through degree four. No cycle expansion,
log derivative or rank-one update is used in the evaluation.
"""
from math import factorial, prod
from fractions import Fraction
from random import Random
from functools import lru_cache
import sympy as sy


@lru_cache(None)
def weights(degree, index):
    x = sy.Symbol("x")
    full = sy.Poly(prod(x - i for i in range(degree + 1)), x)
    out = []
    for i in range(degree + 1):
        q, rem = full.div(sy.Poly(x - i, x))
        assert not rem
        out.append(Fraction(int(q.nth(index)), int(q.eval(i))))
    return out


def terms(R, M, X):
    n = len(X)
    degree = 4 * n
    rows = []
    # The j-th coefficient of z has degree at most j in s.
    for s in range(5):
        A = R + s * M
        columns = [
            (A**j) * sy.diag(*(x**j for x in X)) * (24 // factorial(j))
            for j in range(5)
        ]
        vals = []
        for z in range(degree + 1):
            mat = columns[-1]
            for part in columns[-2::-1]:
                mat = z * mat + part
            vals.append(int(mat.det(method="domain-ge")))
        rows.append(
            [
                sum(x * w for x, w in zip(vals, weights(degree, j))) / 24**n
                for j in (3, 4)
            ]
        )
    return tuple(
        sum(row[i] * w for row, w in zip(rows, weights(4, i + 1))) for i in range(2)
    )


def run():
    rng = Random(1347)
    cubic_checks = quartic_checks = nonzero = 0
    for m in (4, 5, 6):
        n = m + 1
        L = sy.Matrix(list(range(1, m)) + [-sum(range(1, m)), 0])
        U = sy.Matrix([1] * m + [0])
        R = U * L.T
        for is_constant in (False, True):
            for _ in range(3):
                M = sy.Matrix(n, n, lambda i, j: rng.randint(-3, 3))
                if is_constant:
                    c = rng.randint(-3, 3)
                    for i in range(m):
                        M[i, 0] += c - sum(M[i, j] for j in range(m))
                v = M * U
                M[0, 0] -= L.dot(v)
                v = M * U
                assert L.dot(v) == 0
                # For an unrestricted cubic only the first trace is needed.
                if is_constant:
                    M[0, m] -= L.dot(M[:, m])
                    assert L.dot(M * v) == 0
                M[m, m] -= M.trace()
                x = sy.Matrix([rng.randint(-4, 4) for i in range(n)])
                a, b = terms(R, M, x)
                cubic = (
                    sum(
                        L[i] * L[j] * (v[i] - v[j]) * x[i] ** 2 * x[j]
                        for i in range(m)
                        for j in range(m)
                    )
                    / 2
                )
                assert a == cubic
                cubic_checks += 1
                if is_constant:
                    assert a == 0
                    y = x - sy.ones(n, 1) * x[m]
                    d = L.multiply_elementwise(M * v)
                    y3 = y.applyfunc(lambda t: t**3)
                    quartic = (L.dot(y) * d.dot(y3) - L.dot(y3) * d.dot(y)) / 6
                    assert b == quartic
                    quartic_checks += 1
                    nonzero += int(b != 0)
    assert nonzero > 0
    print(
        f"{cubic_checks} cubics, {quartic_checks} quartics, {nonzero} nonzero quartic controls passed."
    )


if __name__ == "__main__":
    run()
