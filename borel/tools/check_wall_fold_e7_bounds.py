"""Exact high-variance bounds in WALL_FOLD_E7_PARITY.md.

Run with sage -python. Each positive label is written as one plus a
nonnegative variable in turn. No chamber-wall assumptions are needed.
"""
from audit_e7_axis_moments import (
    QQ,
    PolynomialRing,
    basis,
    dot,
    independent,
    matrix,
    norm,
    ones,
    sample,
)
from check_wall_fold_compact import tests
from math import comb

Q = QQ
P = PolynomialRing(Q, names=tuple("y%d" % i for i in range(7)))
coeff = independent(5)
x = tuple(1 + y for y in P.gens())
tests_x = [ones] + [tuple(1 + int(i == j) for i in range(7)) for j in range(7)]
samples = [sample(xi, 5) for xi in tests_x]
raw = []
for j in range(6):
    rows = matrix(Q, [basis(j, y) for y in tests_x])
    assert rows.rank() == rows.ncols()
    assert list(rows * coeff[j]) == [v[j] for v in samples]
    b = dot(coeff[j], basis(j, x))
    raw.append(
        b
        - sum(
            comb(2 * j, 2 * l) * raw[l] * dot(coeff[j - l], basis(j - l, ones))
            for l in range(j)
        )
    )
assert raw[1] == (2 * norm(x) - 399) / 133
# Represent all moments over the common denominator variance^5.
M = [m * raw[1] ** (5 - j) for j, m in enumerate(raw)]
for i in range(7):
    print("node", i + 1, flush=True)
    sub = tuple(y + int(k == i) for k, y in enumerate(P.gens()))
    for j, f in enumerate(tests([p(*sub) for p in M])):
        assert f.constant_coefficient() > 0 and min(f.coefficients()) >= 0, (i, j)
print("PASS E7 all positive-label charts")
