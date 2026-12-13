"""Independent exact checks for SPIN_ODD_SINGLETON.md.

Divide the Weyl columns by t-t^-1, so the n-row formula uses Chebyshev
polynomials and ordinary confluent jets of those polynomials. Compare
to the three-row formula using barycentric coefficients. No limit
identities or inexact roots are used. Python and SymPy.
"""

from itertools import combinations
from math import comb, prod
import sympy as sp


def det_chebyshev(e, z):
    # U_{E-1}((2+x)/2) = sum_j binom(E+j,2j+1) x^j
    return sum(comb(e+j, 2*j+1)*(z-2)**j for j in range(e))


def direct(E, letters):
    t = [x + 1/x for x in letters]
    n = len(E)
    rows = [[det_chebyshev(e, z) for e in E] for z in t]
    rows += [[comb(e+j, 2*j+1) for e in E] for j in range(n-3)]
    den = prod((x-2)**(n-3) for x in t) * prod(x-y for x, y in combinations(t, 2))
    # Overall sign convention of the pinned rows is irrelevant.
    return sp.cancel(sp.Matrix(rows).det()/den)


def columns(E):
    b = [sp.S.One / (e*prod(e*e-u*u for u in E if u != e)) for e in E]
    c = [x*(e*e-E[0]**2) for e, x in zip(E, b)]
    d = [x*(e*e-E[1]**2) for e, x in zip(E, c)]
    return b, c, d


def reduced(E, letters):
    rows = [[sum(a*(x**e-x**(-e)) for e, a in zip(E, col))
             for col in columns(E)] for x in letters]
    t = [x + 1/x for x in letters]
    den = prod((x-2)**(len(E)-3) for x in t)
    den *= prod(x-1/x for x in letters) * prod(x-y for x, y in combinations(t, 2))
    return sp.cancel(sp.Matrix(rows).det()/den)


def test_confluence():
    cases = [(10, 8, 6, 4, 2), (17, 15, 9, 7, 5), (15, 11, 8, 6, 2),
             (25, 23, 21, 13, 10, 5, 3), (21, 18, 15, 13, 11, 8, 6, 4, 2)]
    test_letters = [(2, 3, 5), (7, -3, -5), (-2, 4, -9), (-11, 3, 7)]
    for E in cases:
        n = len(E)
        for j, col in enumerate(columns(E)):
            # Exact odd-log orders at the positive pin.
            for k in range(n-j):
                moment = sum(a*e**(2*k+1) for a, e in zip(col, E))
                assert bool(moment) == (k == n-j-1)
        ratios = set()
        for raw in test_letters:
            letters = tuple(map(sp.Rational, raw))
            q, p = direct(E, letters), reduced(E, letters)
            assert p and q
            ratios.add(sp.cancel(p/q))
        assert len(ratios) == 1
    print("Full confluence versus three rows: 20 rational tests and all positive-pin orders")


def test_minors():
    u, v = sp.symbols("u v")
    # Exact regularity and signs after division by coincident-square Vandermonde.
    for i, j in combinations(range(13), 2):
        L = sp.cancel((u**(2*i+1)*v**(2*j+1) -
                       u**(2*j+1)*v**(2*i+1))/(u*u-v*v))
        h = j-i-1
        H = sum(u**(2*a)*v**(2*h-2*a) for a in range(h+1))
        assert sp.expand(L + (u*v)**(2*i+1)*H) == 0
        if h:
            S = sp.cancel((u*sp.diff(H, u)-v*sp.diff(H, v))/(u*u-v*v))
            # All nonzero coefficients are positive and pure endpoint
            # monomials occur, so the expression has the claimed strict sign.
            assert min(sp.Poly(S, u, v).coeffs()) > 0
            assert S.subs({u: 1, v: 0}) and S.subs({u: 0, v: 1})
    print("Confluent minors and gradient separation: 78 odd-order pairs")


if __name__ == "__main__":
    test_confluence()
    test_minors()

