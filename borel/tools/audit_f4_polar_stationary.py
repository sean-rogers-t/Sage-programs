"""Exact calculations for F4_POLAR_REVIEW §§12-15. Python 3 with SymPy."""
from sympy import (Matrix, Poly, cancel, diff, expand, factor, hessian, symbols,
                  )
from audit_f4_polar_jets import P6, P3, ABC, x, y, z, XYZ, equal

def fractions():
    m, n, L, v, w = symbols("m n L v w")
    equal(m*(v+1)*(w-1)-n*(w+1)*(v-1),
          -(n-m)*(v*w-1)+(m+n)*(w-v))
    # First three jets vanish after v=t^m, w=t^n.
    for k in (1, 2):
        falling = lambda a: a if k == 1 else a*(a-1)
        equal((n-m)*falling(m+n)-(m+n)*(falling(n)-falling(m)), 0)
    # Ratio recovered from cofactors.
    numerator = (m+L)*v+(m-L)
    denominator = (m-L)*v+(m+L)
    equal(L*(numerator+denominator)*(v-1), m*(v+1)*(numerator-denominator))
    # 2(B-2)(3B+4) >= (B-1)(3B+7) for B>=4
    b = n+4
    assert min(Poly(expand(2*(b-2)*(3*b+4)-(b-1)*(3*b+7)), n).all_coeffs()) >= 0
    assert 2**5 == (4-2)*(3*4+4)
    print("Three-frequency fraction identities and inequality induction passed")


def no_cubic_component():
    for j in (1, 2, 3):
        mons = [x**u*y**v*z**(j-u-v) for u in range(j+1) for v in range(j-u+1)]
        rows = []
        for X, Y, Z in ((x,y,z), (y,z,x), (z,x,y)):
            for sign in (-1,1):
                for power in range(1,j+1):
                    rows.append([Poly(h.subs(X, sign*Y), Z, Y)
                                 .coeff_monomial(Z**power*Y**(j-power))
                                 for h in mons])
        assert Matrix(rows).rank() == len(mons)
    equal(P3.subs({ABC[0]: ABC[1]}),
          (x-y)*(-ABC[1]*(x*y+z*z)+ABC[2]*z*(x+y)))
    for i in range(3):
        assert P6.subs(XYZ[i], 0) != 0
    print("No repeated fiber component avoiding signed diagonals (degrees 1,2,3)")


def check_tie():
    U, V, a, b, t, w = symbols("U V a b t w")
    L0 = t**2-8*z**2*w+16*z**4+a*t+b*z
    L = L0.subs({t: U**2-V**2, w: U**2+V**2})
    equal(L, 16*((x*x-z*z)*(y*y-z*z)+a*x*y/4+b*z/16).subs(
             {x:(U+V)/2, y: (U-V)/2}))
    lp = L0.diff(w)+L0.diff(t)
    lr = L0.diff(w)-L0.diff(t)
    p = (w+t)/2
    r = (w-t)/2
    w0 = 4*z**2+b/(16*z)
    test = lambda f: cancel(f.subs(w, w0))
    equal(test((p*lp-r*lr)*16*z), a*b+64*a*z**3+2*b*t)
    equal(test(L0+p*lp+r*lr), 3*t**2-48*z**4+2*a*t)
    e = test(L0+2*p*lp)
    equal(e.subs(t,-4*z**2-a/2), -a*a/4+8*a*z*z-b*z/2)
    equal(e.subs(t,w0)*256*z*z, 48*a*b*z+3072*a*z**4+5*b**2+512*b*z**3)
    equal(diff(L,U,z), -32*U*z)
    equal(diff(U*L, U, 2), U*(6*lp.subs({t:U**2-V**2, w:U**2+V**2})+8*U**2))
    for E, W, sign in ((U,V,-1),(V,U,1)):
        rules = {W**2: 4*z**2-sign*a/2}
        here = lambda f: expand(f.subs(E,0)).subs(rules)
        equal(here(diff(L,z)), 8*sign*a*z+b)
        equal(here(hessian(L, (W,z)).det()), 64*sign*a*rules[W**2])
        equal(here(diff(L,E,2)).subs(z**2,-sign*a/16), 2*sign*a)
        # First solve W stationarity, impose d_Z L=0, and then L=0.
        ltheta = L.subs(E,0).subs(rules).subs(b,-8*sign*a*z)
        equal(ltheta,-a*a/4-4*sign*a*z*z)
    print("Stationary quartic tie elimination and special-cubic Hessian passed")


if __name__ == "__main__":
    fractions()
    no_cubic_component()
    check_tie()
