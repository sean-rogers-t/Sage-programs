"""Exact checks for the partial Legendre, transverse and pin-jet arguments.

Run from borel with python -B tools/check_a_strict_change_legendre.py
"""

from itertools import combinations
import sympy as s


def assert_zero(expr):
    if isinstance(expr, s.MatrixBase):
        for item in expr:
            assert_zero(item)
        return
    numerator = s.cancel(expr).as_numer_denom()[0]
    assert s.expand(numerator) == 0, expr


def schur_test():
    x, y, z, t, eta, lam = s.symbols("x y z t eta lam")
    D = 2+3*y+z
    A = y**2*z - 2*z**2+y
    g = (lam+A)*x + D*x**2/2 + z**3+y*z+y**4
    xi = (eta*t-A)/D
    gred = g.subs(x, xi)-(lam+eta*t)*xi
    p = s.Matrix([g.diff(w).subs(x, xi) for w in [y, z]])
    h = s.hessian(g, (x, y, z)).subs(x, xi)
    assert_zero(g.diff(x).subs(x, xi)-lam-eta*t)
    assert_zero(p-s.Matrix([gred.diff(w) for w in [y, z]]))
    xi_z = s.Matrix([xi.diff(w) for w in [y, z]])
    assert_zero(p.diff(t)+eta*xi_z)
    assert_zero(p.jacobian([y, z])-h[1:, 1:]+h[1:, 0]*h[0, 1:]/h[0, 0])
    rem = h.trace()-p.jacobian([y, z]).trace()
    assert_zero(rem*xi.diff(t)-eta*(1+xi_z.dot(xi_z)))
    predicted = s.cancel((1+xi_z.dot(xi_z))/rem)
    assert_zero(p.diff(t, 2)+eta**2*s.Matrix([predicted.diff(w) for w in [y, z]]))
    print("nonconstant radial inverse, Schur and second derivative identities passed")


def denominator_test():
    y, t = s.symbols("y t")
    for D in [1+3*y, 2-y]:
        c = D.diff(y)
        for a in [y, y**2+1, y**4+2*y**2-1]:
            a0 = a.subs(y, -D.subs(y, 0)/c)
            E = y**5-3*y**2
            f = s.cancel((E-(t-a)**2/(2*D)).diff(y))
            poly = s.cancel(f-c*(t-a0)**2/(2*D**2))
            pp = s.Poly(poly, t, y)
            assert pp.degree(t) <= 1
            crit = s.cancel(-D**3*f.diff(y)/c**2)
            assert s.Poly(crit, t, y).degree(t) == 2
            assert s.expand(crit).coeff(t, 2) == 1
            f_lift = poly + D*poly.diff(y)/(2*c)
            assert_zero(f-f_lift-c*crit/(2*D**2))
            assert_zero(f.diff(t, 2)-c/(D**2))
    print("six affine denominators, monic critical equation and output divisibility passed")

def pins():
    for size in range(3, 9):
        x = s.Matrix([s.Integer(i*i+2*i) for i in range(size)])
        lam = s.Matrix([s.Integer(2*i-size+1) for i in range(size)])
        e = s.eye(size)
        D = s.Integer(0)
        L = s.zeros(size)
        H = s.zeros(size)
        for i, j in combinations(range(size), 2):
            v = e[:, i]-e[:, j]
            z = x[i]-x[j]
            D += (lam[i]-lam[j])/z
            L += v*v.T/z**2
            H += (lam[i]-lam[j])*v*v.T/z**3
        assert H*x == L*lam and (x.T*H*x)[0] == D
        assert (lam.T*L*lam)[0] > 0
        assert H.rank() == size-1
        u = s.Matrix([i**3-2*i for i in range(size)])
        t = s.symbols("t")
        y = x+t*u
        face = sum((lam[i]-lam[j])/(y[i]-y[j])
                   for i, j in combinations(range(size), 2))
        assert face.diff(t).subs(t, 0) == -(u.T*L*lam)[0]
        assert face.diff(t, 2).subs(t, 0) == 2*(u.T*H*u)[0]
    assert s.Matrix([[1,-1],[-1,1]]).rank() == 1
    print("pin trace and the first two drift derivatives, sizes 3..8 passed")


def projection_test():
    x, y = s.symbols("x y", real=True)
    vertical = 0
    for degree in range(4, 16):
        h = s.expand_complex((x+s.I*y)**degree)
        for a in [s.re(h), s.im(h), s.re(h)+s.im(h)]:
            a = s.expand(a)
            q = a.diff(y)
            assert s.expand(a.diff(x, 2)+a.diff(y, 2)) == 0
            assert s.gcd(q, a.diff(x)).is_number
            assert s.gcd(q.diff(y), q.diff(x)).is_number
            assert s.expand(3*a-x*a.diff(x)-(3-degree)*a-y*q) == 0
            if q.subs({x:0, y:1}) == 0:
                assert a.diff(x).subs({x:0, y:1}) != 0
                vertical += 1
    print("36 harmonic top forms, checked vertical exceptional directions:", vertical)


def orders():
    count, weights = 0, 0
    for tau in range(1, 32):
        for ell in range(tau, 2*tau+1):
            for q in range(ell+1, 32):
                r = q-ell
                for order in range(q+1, 33):
                    errors = [2*order-ell, order+2*r,
                              order+2*r+tau, order+2*r+2*tau-q]
                    assert min(errors) > order
                    count += 1
        for beta in range(2*tau+1, 65):
            for t in range(beta):
                assert beta+2*min(t, tau)-t > 2*tau
                weights += 1
    print("Schur error bounds and weighted commutator inequalities:", count, weights)


if __name__ == "__main__":
    schur_test()
    denominator_test()
    pins()
    projection_test()
    orders()
