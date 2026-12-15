"""Exact controls for A_STRICT_ROUTE_MOMENT and the final-pin audit."""

from fractions import Fraction as Q
from itertools import permutations
from math import prod

from sympy import Matrix, diag


def check_commutator(n):
    # Independent finite matrices, with the isolated index in position zero.
    d = [Q(i * i - 3 * i - 7, 2 * i + 1) for i in range(n)]
    b = Matrix(n, n, lambda i, j: Q(3 + 2 * i - 7 * j, 3 * i + j + 1))
    v = diag(*d)
    r = b * (b * v - v * b)
    for j in range(1, n):
        t = sum(
            (d[j] - d[i]) * b[0, i] * b[i, j] * b[j, 0]
            for i in range(1, n)
            if i != j
        )
        t += (d[j] - d[0]) * b[0, 0] * b[0, j] * b[j, 0]
        assert r[0, j] * b[j, 0] == t


def check_cluster(m):
    y = [-7, 1, 5, 12, 30, -21, -3, 17, -5][:m]
    r = [prod(t - x for x in y if x != t) for t in y]
    d = [sum(Q(1, t - x) for x in y if x != t) for t in y]
    e = Matrix([[x**i for x in y] for i in range(m)])
    de = Matrix([[0] * m] + [[i * x ** (i - 1) for x in y] for i in range(1, m)])
    a = e.inv() * de
    assert a.rank() == m - 1
    assert a * Matrix([Q(1, x) for x in r]) == Matrix.zeros(m, 1)
    assert list(a.diagonal()) == d
    k, lam_j = -2, 7
    lam = [1 + i**2 for i in range(m)]
    x = [Q(1 + 5 * i, 1 + 2 * i) for i in range(m)]
    rev = [-k * lam[i] * lam_j / x[i] for i in range(m)]
    f = [1 / (r[i] * x[i]) for i in range(m)]
    for i, l in permutations(range(m), 2):
        assert a[i, l] == Q(r[l], r[i] * (y[l] - y[i]))
        mixed = a[i, l] * x[l] * rev[i] + a[l, i] * x[i] * rev[l]
        skew = f[i] / (lam[l] * f[l]) - f[l] / (lam[i] * f[i])
        assert mixed * (y[i] - y[l]) == k * lam[i] * lam[l] * lam_j * skew

    t = [Q(i) for i in range(1, m)]
    t.append(-1 / sum(1 / u for u in t))
    assert sum(1 / u for u in t) == 0
    dot = Q(0)
    for u in t:
        d0 = sum(1 / (u - v) for v in t if u != v)
        mu = sum((1 / u - 1 / v) / (u - v) ** 2 for v in t if u != v)
        assert u * mu == 1 / u**2 - d0 / u
        dot += u * d0
    assert dot == m * (m - 1) // 2


if __name__ == "__main__":
    for size in range(2, 10):
        check_cluster(size)
        check_commutator(size + 1)
    print("Checked 8 commutators, 8 pin clusters and 240 ordered mixed triples.")
