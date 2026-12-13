"""Direct weight checks and symbolic edge audit for WALL_DET_E6_RAY_PARITY.md."""
from collections import Counter
import sympy as sp

from check_wall_det_end_rays import dot, freudenthal, graph, inverses


def edges():
    n, h, z, t = sp.symbols("n h z t")
    c = [2*sp.prod(n*n-j*j for j in range(i))/sp.factorial(2*i)
         for i in range(4)]
    a = sum((-1)**i*x*h**i for i, x in enumerate(c))
    b = sp.expand(-sum(x*z**i for i, x in enumerate(c))-a.subs(h, z+4))
    assert sp.factor(b-(n*n-9)*(n*n-1)*(4*(2*n*n-5)/45+2*n*n*z/15+n*n*z*z/30)) == 0
    generating = (1+t)/((1-t)**7*((1-t)**2+h*t))
    diff = sp.cancel(h**4*generating-(1-t*t)/(t**4*((1-t)**2+h*t)))
    assert sp.diff(diff, h, 4) == 0
    # Verify the general hypergeometric coefficients by the Chebyshev ODE.
    j = sp.symbols("j")
    # For T(h)=2T_n(1-h/2), h(4-h)T''+(2-h)T'+n^2 T=0.
    ratio = -(n*n-j*j)/((2*j+2)*(2*j+1))
    assert sp.simplify((4*j*(j+1)+2*(j+1))*ratio+n*n-j*j) == 0
    for d in range(1, 33):
        # Sturm counts independently test simplicity and sign conclusions.
        x = sp.symbols("x")
        f = sum(sp.binomial(k+7, 7)*(x**k+x**(2*d-k)) for k in range(d))
        f += sp.binomial(d+7, 7)*x**d
        F = sp.Poly(f, x, domain=sp.QQ)
        assert F.gcd(F.diff()).degree() == 0
        assert F.count_roots(-sp.oo, 0) == 2*(d % 2)


def plane(d):
    C = graph(6)
    den, inv = inverses(C)
    lam = (d, 0, 0, 0, 0, 0)
    weights = freudenthal(C, lam, lambda _: True)
    edge = Counter()
    delta, a = sp.symbols("delta a")
    ss = sz = zz = zzz = ff = hh = 0
    for v, mult in weights.items():
        m, n = [dot(inv[k], tuple(x-y for x, y in zip(lam, v)))//den for k in [0, 5]]
        i, j, k = 2*d-m, m-n, n
        assert min(i, j, k) >= 0
        if k == 0:
            edge[j] += mult
        if m > 2:
            continue
        # Direct contribution at (A,B,C)=(-s^-2,-s*z,s/z), z=1+a*delta.
        p, q = -4*d+3*m, j-k
        term = mult*(-1)**k*delta**m*sum(sp.binomial(q, l)*(a*delta)**l for l in range(3-m))
        ss += term*p*p
        sz += term*p*q
        zz += term*q*q
        zzz += term*q**3
        ff += term*q
        hh += term*v[2]**2
    assert edge == Counter({j: sp.binomial(min(j, 2*d-j)+7, 7) for j in range(2*d+1)})
    assert sp.expand(ff).coeff(delta, 1) == sp.expand(zzz).coeff(delta, 1) == 16
    det = sp.expand(ss*zz-sz**2)
    assert det.coeff(delta, 0) == det.coeff(delta, 1) == 0
    implicit, = sp.solve(det.coeff(delta, 2), a)
    hh = sp.expand(hh.subs(a, implicit))
    want = 128*((1-sp.Rational(3, 4*d))**2-1) if d >= 2 else 0
    assert hh == want*delta**2
    print(f"d={d}, dim={sum(weights.values())}, shift={implicit}, transverse={want}")


if __name__ == "__main__":
    edges()
    for d in (1, 2, 3):
        plane(d)

