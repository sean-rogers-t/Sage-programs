"""Orthogonal angular inverses and correlation completion. Independent finite checks."""
from itertools import product
from math import comb, prod
from fractions import Fraction as Q


def height(c):
    return sum(
        max(0, sum(a * b for a, b in zip(c, k)))
        for k in product((-1, 1), repeat=len(c))
    )


def degree(n):
    c = [2 - n] + [1] * n
    p = height(c)
    size = 2**n
    N = (p - size) // 4
    assert 4 * N == p - size and N == 1 + (n - 3) * 2 ** (n - 2)
    U = [height(c[:j] + c[j + 1 :]) for j in range(n + 1)]
    assert U == [n * comb(n - 1, (n - 1) // 2)] + [(n - 2) * 2 ** (n - 1) + 2] * n
    infinity = sum(
        sum(max(0, x) for x in v)
        for e in product((-1, 1), repeat=n + 1)
        for v in [[x * y for x, y in zip(c, e)]]
        if sum(v) == 0
    )
    assert infinity == 2 * n * (n - 1)
    W = 2 * sum(U) - 3 * size - 2 * infinity
    assert W > 0 and W % 4 == 0
    return N, W // 4


def verify(u):
    n = len(u)
    v = prod(u)

    def covariance(i, j):
        if j < i:
            return covariance(j, i)
        a = prod(u[i:j])
        return (a + v / a) / (1 + v)

    R = [[covariance(i, j) for j in range(n)] for i in range(n)]
    A = (1 + v) / (1 - v)
    for i in range(n):
        k = (i + 1) % n
        l = (i - 1) % n
        b = A * u[i] / (1 - u[i] ** 2)
        prev = A * u[l] / (1 - u[l] ** 2)
        a = 1 + b * R[i][k] + prev * R[i][l]
        assert a == A * (1 / (1 - u[l] ** 2) + u[i] ** 2 / (1 - u[i] ** 2))
        for j in range(n):
            assert a * R[i][j] - b * R[k][j] - prev * R[l][j] == int(i == j)
        q = 1 + 2 * b * R[i][k]
        assert q**2 - 4 * b**2 == A**2
        assert (q - A) / (2 * b) == u[i] and (q + A) / (2 * b) == 1 / u[i]
        # Check angular moment independently, by summing all parity weights.
        w = [(1 + x) / (1 - x) for x in u]
        f = h = 0
        for e in product((0, 1), repeat=n):
            if sum(e) % 2:
                continue
            z = prod(x for x, bit in zip(w, e) if bit == 0)
            f += z
            h += z * (1 - 2 * e[i])
        assert h / f == R[i][k]


for n in range(4, 12):
    N, D = degree(n)
    if n <= 9:
        verify([Q((-1) ** (j % 3), j + 2) for j in range(n)])
    if n == 6:
        assert (N, D) == (49, 342)
    print(n, N, D)
