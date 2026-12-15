"""Finite exact controls for A_STRICT_PARITY_INFINITY.md. Requires SymPy."""

from itertools import combinations_with_replacement
from math import gcd, lcm

import sympy as sp


def check_power():
    # Leading scalar cancellation for three distinct transverse slopes.
    f = sp.symbols("f:3")
    a = sp.symbols("a:3")
    t, u, c = sp.symbols("t u c")
    g = [f[(i+1) % 3] - f[(i+2) % 3] for i in range(3)]
    assert sum(g) == 0
    assert sp.expand(sum(y * (t + x*u) for x, y in zip(f, g))) == 0
    w = [c*x/y for x, y in zip(a, g)]
    assert sp.simplify(sum(x/y for x, y in zip(a, w))) == 0
    assert sp.simplify(sum(z*x/y for x, y, z in zip(a, w, f))) == 0
    assert sp.expand(sum(x*y for x, y in zip(w, g)) - c*sum(a)) == 0


def check_degrees():
    signatures = set()
    for a in combinations_with_replacement(range(1, 49), 3):
        A = sum(a)
        e = [A // gcd(x, A) for x in a]
        s = sum(sp.Rational(1, x) for x in e)
        assert s <= 1
        if s == 1:
            signature = tuple(sorted(e))
            signatures.add(signature)
            k = lcm(*e)
            signs = {(-1)**(k//x) for x in e}
            assert len(signs) == 2 or len(set(a)) == 1
    assert signatures == {(2, 3, 6), (2, 4, 4), (3, 3, 3)}

    # Directly differentiate the projective polar map at a multiple root.
    t = sp.Symbol("t")
    for n in range(2, 10):
        for h in range(1, n):
            f = t**h * (1 + 2*t)**(n-h)
            polar = sp.cancel(t - n*f / sp.diff(f, t))
            assert polar.subs(t, 0) == 0
            assert sp.diff(polar, t).subs(t, 0) == 1 - sp.Rational(n, h)


def check_quadratic():
    # A rank-four quadric satisfying the mixed derivative and harmonic
    # constraints. Its isotropic zeros exhibit the forbidden pole point.
    x, y, z, t = X = sp.symbols("x y z t")
    q = x*x + y*y + z*z - 5*t*t
    F = sp.expand(q*q - sp.Rational(1, 12)*240*t**4)
    assert sp.expand(sum(sp.diff(F, u, 2) for u in X)) == 0
    for u in X[:3]:
        assert sp.expand(sp.diff(F, u) - 4*q*u) == 0
    test = {x: 1, y: sp.I, z: 0, t: 0}
    assert q.subs(test) == 0
    assert all(L.subs(test) != 0 for L in (x-y, y-z, z-x))
    assert sp.diff(F, t).subs(test) == 0


def check_linear():
    # Tangential polynomial with a nonzero trace and its harmonic extension.
    x, y, z, u = X = sp.symbols("x y z u")
    r = (x+y)*(y+z)*(z+x)
    F = u*r - u**3*sum(sp.diff(r, t, 2) for t in X[:3])/6
    assert sp.expand(sum(sp.diff(F, t, 2) for t in X)) == 0
    assert sp.diff(F, u).subs(u, 0) == r
    assert all(sp.diff(F, t).subs(u, 0) == 0 for t in X[:3])


if __name__ == "__main__":
    check_power()
    check_degrees()
    check_quadratic()
    check_linear()
    print("Triple slopes, ramification, quadric and harmonic extensions passed")
