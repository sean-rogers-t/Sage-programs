"""Exact low-weight check over Q, independent of the trigonometric argument."""
import sympy as s

z, t, x = s.symbols("z t x")


def critical(poly, variable):
    a, b = s.fraction(s.cancel(poly))
    c = s.Poly(s.diff(a, variable)*b-a*s.diff(b, variable), variable)
    c = c.exquo(c.gcd(s.Poly(b**2, variable)))
    assert c.is_sqf
    return s.Poly(s.resultant(c.as_expr(), a-t*b, variable), t).monic()


def check(n, chi):
    f = s.cancel(z*s.diff(chi.subs(x, z+1/z), z))
    v = critical(f, z)
    assert v.degree() == 2*n
    g = v.gcd(v.diff())
    if n % 2:
        assert g.degree() == n-1
        single = v.exquo(g*g)
        assert single.degree() == 2 and single.is_sqf and single.gcd(g).degree() == 0
        assert s.cancel(f.subs(z,-1/z)-f) == 0
        assert all(single.eval(s.simplify(f.subs(z,w))) == 0 for w in [s.I,-s.I])
    else:
        assert g.degree() == n and g*g == v
        a, b = s.fraction(f)
        def half(p):
            d = s.Poly(p,z).as_dict()
            assert all(k%2 == 0 for k, in d)
            return sum(c*x**(k//2) for (k,),c in d.items())
        h = half(a)/half(b)
        assert critical(h, x) == g
        r = s.Poly(half(a)-t*half(b), x)
        assert r.degree() == n and r.TC() == -r.LC()


if __name__ == "__main__":
    a, b = s.Integer(1), x
    for n in range(1, 25):
        check(n, b)
        a, b = b, s.expand(x*b-a)
    print("A1 finite critical multiplicities verified for weights 1 through 24.")
