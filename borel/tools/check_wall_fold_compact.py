"""Common E6 and E7 compact-axis polynomial tests. Run via the individual verifiers."""
from math import comb, factorial
from sage.all import QQ as Q
from audit_e7_peak import run as check_majorant

check_majorant()

h = Q(107) / 100
c = Q(605) / 1000
T = Q(222) / 100


def bern(cs, l, r):
    n = len(cs) - 1
    # coefficients of the polynomial in l+(r-l)*t
    d = [
        sum(cs[k] * comb(k, i) * l ** (k - i) * (r - l) ** i for k in range(i, n + 1))
        for i in range(n + 1)
    ]
    return [
        sum(d[i] * Q(comb(j, i)) / comb(n, i) for i in range(j + 1))
        for j in range(n + 1)
    ]


def tests(M):
    base = [(-1) ** k * M[k + 1] / factorial(2 * k + 1) for k in range(5)]
    yield sum(base[:4]) - c * M[0]
    yield M[2] - h * h * M[3] / 6
    yield M[0] - h * h * M[2] / 6
    deriv = [-(2 * k + 1) * base[k] for k in range(5)]
    yield from bern(deriv, h * h, Q(9) / 4)
    sine = base[:3] + [Q(87) / 100 * base[3], base[4] / 2]
    poly = [c * M[0]] + [M[0].parent()(0)] * 9
    for i, s in enumerate(sine):
        poly[2 * i + 1] = -s
    yield from bern(poly, Q(3) / 2, T)


w = T / 2
assert 2 * c * (w - w**3 / 6 + w**5 / 120 - w**7 / 5040) > Q(108) / 100
assert T / 4 < c
assert all((Q(108) / 100) ** 2 * k * k < c * c * 4 * 2**k for k in range(1, 5))
