"""Direct Gelfand-Tsetlin and bordered determinant checks.

Run with unoptimized Python and SymPy. No project character code used.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache

import sympy as s

if not __debug__:
    raise RuntimeError("Use assertions.")


@lru_cache(None)
def branching(v, u):
    """Schur partition (v+u,u,0), normalized letters (1,x,xy)."""
    m = Counter()
    for a in range(u, u+v+1):
        for b in range(u+1):
            for c in range(b, a+1):
                m[v+u-c, v+2*u-a-b] += 1
    assert sum(m.values()) == (v+1)*(u+1)*(v+u+2)//2
    return m


def jets(m, i, j, n):
    """Log derivatives first, then x=-1+Z y, through order n."""
    from math import comb
    data = [0]*(n+1)
    for (a, b), c in m.items():
        for k in range(min(a, n-b)+1):
            data[b+k] += c*(a**i)*(b**j)*comb(a, k)*(-1)**(a-k)*Z**k
    return data


def check_jets(v, u):
    m = branching(v, u)
    n = 3 if v%2 else 2
    E = s.Rational(v*(v+2), 4)
    C = s.Integer(v+1)/2
    indices = [(0, 0), (1, 0), (0, 1)]
    M = [[jets(m, a+c, b+d, n) for a,b in indices] for c,d in indices]
    coeff = [0]*(n+1)
    for i in range(n+1):
        for j in range(n+1-i):
            for k in range(n+1-i-j):
                a,b,c = [m0[i] for m0 in M[0]]
                d,e,f = [m0[j] for m0 in M[1]]
                g,h,r = [m0[k] for m0 in M[2]]
                coeff[i+j+k] += a*(e*r-f*h) + b*(f*g-d*r) + c*(d*h-e*g)
    assert all(s.expand(x) == 0 for x in coeff[:-1])
    if v%2:
        assert M[0][0][0] == 0 and M[0][0][1] == C*Z
        val = C*Z*(Z+4)-9*int(u==2) if u>1 else Z*(C*Z-4)
        assert s.expand(coeff[-1]+C**2*val) == 0
    else:
        assert M[0][0][0] == 1
        assert s.expand(coeff[-1]-(E*(Z+4*int(u>1))-1)) == 0


def check_exception():
    m = branching(7, 1)
    piv = s.zeros(3)
    for (a,b), c in m.items():
        r = s.Matrix([1, a, b])
        piv += r*r.T*c*2**a*s.Rational(-3,2)**b
    assert piv[0,0] == 4224 and piv.det() == -125971200


def check_sign(v, u):
    m = branching(v, u)
    C, D = (v+1)//2, (u+1)//2
    b = [0]*(v+2*u+2)
    c = [0]*(v+2*u+2)
    for (i,j), t in m.items():
        b[j] += (-1)**i * t * i
    for (i,j), t in branching(v+1, u).items():
        c[j] -= (-1)**i * t
    assert all(k==0 for k in b[1::2]+c[1::2])
    assert b[::2] == [-C]*D+[D]*C+[0]*(len(b[::2])-C-D)
    assert c[::2] == [-1]*D+[0]*(len(c[::2])-D)
    # Ordinary t coefficients in the log derivative quotient at 0.
    if D > 1:
        def curv(a):
            u = Fraction(a[2], a[0])
            return [u, 4*Fraction(a[4], a[0])-2*u*u]
        w, p = curv(b)
        r, q = curv(c)
        l0 = -Fraction(c[0], b[0])*r/w
        l1 = l0*(Fraction(c[2], c[0])-w+q/r-p/w)
        assert l0 == -Fraction(1, C)
        if C == 1:
            assert l1 == (-8 if D == 2 else 0)


def check_border():
    b, bp, bpp, c, cp, cpp, L, z = s.symbols("b bp bpp c cp cpp L z")
    a, d, g, h, i = s.symbols("a d g h i")
    # Terms differentiated at fixed x,y,z before delta = Lz is inserted.
    M = s.Matrix([[(b*L+c)*z, b+d*z, (bp*L+cp)*z, c*z],
                  [b+d*z, a+i*z, bp+g*z, h*z],
                  [(bp*L+cp)*z, bp+g*z, (bpp*L+cpp)*z, cp*z],
                  [c*z, h*z, cp*z, c*z]])
    poly = s.Poly(M.det(method="berkowitz"), z)
    assert not poly.nth(0) and not poly.nth(1)
    assert s.expand(poly.nth(2)+b*b*(c*cpp-cp**2)+L*b*c*(b*bpp-bp**2)) == 0


if __name__ == "__main__":
    Z = s.Symbol("Z")
    check_border()
    check_exception()
    for v in range(1, 13):
        for u in range(1, 13):
            check_jets(v, u)
            if v%2 and u%2:
                check_sign(v, u)
    print("A2 triangular tests passed: 144 direct moment jets, 36 sign pairs,")
    print("one exceptional rational evaluation, universal 4x4 bordered coefficient.")
