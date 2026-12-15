"""Support and tensor checks for the longest-cycle stationary-value test.

These are finite controls. The general proof is in A_STRICT_SECOND_SQUARE.md.
"""

from itertools import combinations
from math import prod

import sympy as s


def support(d, selected):
    selected = sorted(selected)
    gaps = tuple((x-selected[i-1]) % d or d for i, x in enumerate(selected))
    yield dict(zip(selected, gaps))
    if len(selected) == 2 and 1 in gaps:
        yield dict(zip(selected, reversed(gaps)))


def gap_checks():
    # With an inactive slot, place it at 0 by rotation.
    for d in range(5, 25):
        for first in (0, 1):
            active = set(range(first, d))
            covered = set()
            for i in active:
                j = (i+1) % d
                if j not in active:
                    continue
                safe = [k for k in active-{i, j} if all(
                    term[k] != 1 for selected in ((i, k), (j, k), (i, j, k))
                    for term in support(d, selected))]
                if safe:
                    covered.update((i, j))
                else:
                    assert (d, first, i, j) == (5, 1, 2, 3)
            assert covered == active
    assert [t for c in ((2, 3), (2, 4), (2, 3, 4))
            for t in support(5, c) if t[2] == 1] == [{2: 1, 3: 4}]
    for m in range(4, 24):
        terms = []
        for n in range(1, 4):
            for c in combinations((m-2, m-1, m), n):
                for t in support(m+1, (0,)+c):
                    if t[0] == 1:
                        terms.append(tuple(t.get(i, 0) for i in (m-2, m-1, m)))
        assert set(terms) == {(0, 0, m), (0, m-1, 1),
                              (m-2, 0, 2), (m-2, 1, 1)}


def tensor():
    # Compare with a polynomial coefficient expansion in ordinary variables.
    q = s.symbols("q0:10")
    x = s.Matrix(s.symbols("x0:4"))
    Q = s.zeros(4)
    for i, (j, k) in enumerate((j, k) for j in range(4) for k in range(j, 4)):
        Q[j, k] = Q[k, j] = q[i]
    c = s.Symbol("c")
    for sign in (0, 1):
        L = s.Matrix([1, 1, 1, sign])
        F = s.Poly((x.dot(Q*x))**2-c*(x.dot(L))**4, *x)
        def T(a, b, d, e):
            return (Q[a,b]*Q[d,e] + Q[a,d]*Q[b,e] + Q[a,e]*Q[b,d]
                    - 3*c*L[a]*L[b]*L[d]*L[e])
        for j in range(4):
            i, k, l = (j+1) % 4, (j+2) % 4, (j+3) % 4
            assert s.expand(F.coeff_monomial(x[j]**3*x[k])*3-4*T(j,j,j,k)) == 0
            assert s.expand(F.coeff_monomial(x[j]**2*x[i]**2)-2*T(j,j,i,i)) == 0
            assert s.expand(F.coeff_monomial(x[j]**2*x[i]*x[l])-4*T(j,j,i,l)) == 0
        assert s.expand(F.coeff_monomial(prod(x))-8*T(0,1,2,3)) == 0
    # D E + E c/D = 6 c and D E + D c/E = 6 c.
    a, b = s.symbols("a b")
    f = a*b + b*c/a - 6*c
    assert s.cancel(f - f.subs({a:b, b:a}, simultaneous=True)
                    - c*(b*b-a*a)/(a*b)) == 0
    assert s.expand(f.subs(b, a) - a*a + 5*c) == 0
    assert s.expand(f.subs(b, -a) + a*a + 7*c) == 0


if __name__ == "__main__":
    gap_checks()
    tensor()
    print("Stationary-value tensor and gap controls passed")
