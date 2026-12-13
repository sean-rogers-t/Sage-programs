"""Compact and independent algebraic oddness checks for all F4 weights.
Run with sage -python, optionally adding --independent.
"""
from audit_f4_axis import (
    QQ,
    PolynomialRing,
    R,
    t,
    actual,
    alternant,
    dot,
    matrix,
    moments,
    small,
)
from check_wall_fold_compact import tests
from sage.all import AA
import sys


def high():
    # The older script's m_j are exact raw moment polynomials on labels y+1.
    # The last chart starts at label 2. This leaves only omega_4, in cases().
    m, _ = moments(5)
    P = m[0].parent()
    for i in range(4):
        x = tuple(
            y + (2 if i == 3 else 1) * int(k == i) - 1 for k, y in enumerate(P.gens())
        )
        M = [p(*x) * m[1](*x) ** (5 - j) for j, p in enumerate(m)]
        for j, f in enumerate(tests(M)):
            assert f.constant_coefficient() > 0 and min(f.coefficients()) >= 0, (i, j)
    print("PASS all shifted F4 label charts", flush=True)


def cases(l=(0,) * 4, i=0):
    x = actual(tuple(k + 1 for k in l))
    var = (dot(x, x) - 39) / 13
    if var >= 15:
        return
    if var:
        yield l, var
    for j in range(i, 4):
        yield from cases(l[:j] + (1 + l[j],) + l[j + 1 :], j)


def peak(l, var):
    a, f, _ = alternant(tuple(k + 1 for k in l))
    b, q, _ = alternant((1,) * 4)
    d = a - b
    p, rem = f.quo_rem(q)
    assert not rem and p.degree() == 2 * d and p == p.reverse()
    assert 2 * sum(p[d + j] * j * j for j in range(1, d + 1)) == p(1) * var
    assert 2 * sum(p[d + j] * j**4 for j in range(1, d + 1)) < 3 * p(1) * var**2
    cheb = [R.zero(), R.one()]
    for j in range(2, d + 1):
        cheb.append(2 * t * cheb[-1] - cheb[-2])
    u = sum(j * p[d + j] * cheb[j] for j in range(1, d + 1))
    h = t * u - (1 - t * t) * u.derivative()
    g = (1 - t * t) * u * u
    candidates = [y for y, m in h.roots(AA) if -1 < y < 1]
    winner = max(candidates, key=g)
    assert g(winner) > 0 and all(g(winner) > g(y) for y in candidates if y != winner)
    assert u(winner) > 0 and h.derivative()(winner) > 0
    w = (QQ(135) / 100) ** 2 / var
    assert w < 9 and winner > 1 - w / 2 + w * w / 24, l
    return d


if __name__ == "__main__":
    high()
    rows = list(cases())
    assert len(rows) == 183 and any(l == (0, 0, 0, 1) for l, v in rows)
    print("small", len(rows), min(v for l, v in rows), flush=True)
    print("maximum axis height", max(peak(l, v) for l, v in rows), flush=True)
    if "--independent" in sys.argv:
        for l, v in rows:
            small(l)
        print("PASS rational resultants and modular tests")
