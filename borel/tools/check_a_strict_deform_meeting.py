"""Exact local checks for A_STRICT_DEFORM_MEETING.md.

The matrices testing the balancing estimate satisfy the three mixed
coefficient bounds. They are not claimed to arise from actual characters.
"""

from itertools import combinations
from math import factorial

import sympy as sy

z = sy.Symbol("z")
# Work in units of z, with tau = z**12.
UNIT = 12


def order(f):
    numerator, denominator = sy.cancel(f).as_numer_denom()
    if numerator == 0:
        return sy.oo
    return (
        sy.Poly(numerator, z).terms()[-1][0][0]
        - sy.Poly(denominator, z).terms()[-1][0][0]
    )


def balancing(t, r):
    """Put opposite relative errors exactly at the triangle threshold."""
    labels = range(5)
    l = sy.Matrix([1, 2, 3, -6 - z**r, z**r])
    edge = max(0, (UNIT - 2 * t - r) // 2)
    assert r + 2 * t + 2 * edge >= UNIT
    b = z**t * sy.ones(5, 1) * l.T
    for i in range(4):
        q = 1 + (i + 1) * z**edge
        b[i, 4] *= q
        b[4, i] /= q
    # Hide these valuations by an unbalanced diagonal conjugation.
    gauge = sy.diag(z**12, z**-11, z**8, z**-2, z**-9)
    b = gauge.inv() * b * gauge
    assert any(order(v) < 0 for v in b)
    for i in labels:
        assert sy.cancel(b[i, i] - z**t * l[i]) == 0
    for i, j in combinations(labels, 2):
        assert sy.cancel(b[i, j] * b[j, i] - z**(2 * t) * l[i] * l[j]) == 0
    defects = []
    for i, j, k in combinations(labels, 3):
        v = b[i, j] * b[j, k] * b[k, i] + b[i, k] * b[k, j] * b[j, i]
        defects.append(order(v - 2 * z**(3 * t) * l[i] * l[j] * l[k]))
    assert min(defects) >= UNIT + t
    recovered = sy.eye(5)
    u, m = sy.ones(5, 1), l.copy()
    inside = r < UNIT - 2 * t
    if inside:
        assert r % 2 == 0
        u[4] = m[4] = z**(r // 2)
    else:
        m[0] += m[4]
        u[4] = m[4] = 0
    for j in range(1, 5 if inside else 4):
        recovered[j, j] = z**t * m[j] / b[0, j]
    if not inside:
        row = min(order(b[4, i] * recovered[i, i]) for i in range(4))
        recovered[4, 4] = z**(row - UNIT // 2)
    new = recovered.inv() * b * recovered
    assert u.dot(m) == 0
    error = min(order(v) for v in new - z**t * u * m.T)
    assert error >= UNIT // 2
    if inside:
        assert error == UNIT // 2
        assert min(defects) == UNIT + t


def compositions(total, n):
    if n == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for rest in compositions(total - first, n - 1):
                yield (first,) + rest


def determinant_check(moving):
    """Extract every quartic coefficient by differentiating full columns."""
    l = sy.Matrix([1, 2, 3, -6, 0])
    u = sy.Matrix([1, 1, 1, 1, 0])
    a = sy.Matrix([1, 1, 3, 2, 0])
    assert l.dot(a) == 0
    m, v = l.copy(), u.copy()
    if moving:
        v[4] = m[4] = z
        m[0] -= z**2
    r = v * m.T
    perturb = sy.zeros(5)
    for i in range(4):
        perturb[i, 4] = a[i]
        perturb[4, i] = -a[i] * m[i] if moving else 1 + i
    assert r**2 == sy.zeros(5) and (r * perturb).trace().expand() == 0
    b = r + z**6 * perturb
    powers = [sy.eye(5)]
    for j in range(1, 5):
        powers.append((b * powers[-1] / j).applyfunc(sy.expand))
    y = sy.Matrix(sy.symbols("y:5"))
    coeff = 0
    for degrees in compositions(4, 5):
        if degrees[4]:
            continue
        columns = sy.Matrix.hstack(*(powers[d][:, i] for i, d in enumerate(degrees)))
        literal = sy.expand(columns.det(method="domain-ge"))
        assert order(literal) >= 12
        mon = sy.prod(y[i]**d for i, d in enumerate(degrees))
        coeff += literal.coeff(z, 12) * mon
    top = perturb.subs(z, 0)
    assert l.dot(top * u) == l.dot(top**2 * u) == 0
    d = top**2 * u
    predicted = sum(
        l[i] * l[j] * (d[i] - d[j]) * y[i]**3 * y[j] / factorial(3)
        for i in range(4) for j in range(4)
    )
    assert sy.expand(coeff - predicted) == 0
    assert (sy.expand(coeff) == 0) == moving


if __name__ == "__main__":
    count = 0
    for t in range(6):
        for r in sorted({2, max(2, 10 - 2*t), 12 - 2*t, 14 - 2*t}):
            balancing(t, r)
            count += 1
    determinant_check(False)
    determinant_check(True)
    print(f"PASS: {count} gauges and all active quartic coefficients with fixed and moving rank-one factors")
