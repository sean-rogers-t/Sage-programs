"""Exact symbolic checks for the signed angular calculations in F4_POLAR_REVIEW.

Usage: python tools/audit_f4_polar_jets.py (SymPy). Not a numerical sampling
test. Sines and cosines of the omitted-label displacements are indeterminates.
"""
from itertools import combinations

from sympy import (I, Matrix, Poly, diff, expand, factorial, hessian, symbols,
                   simplify, factor)

x, y, z = XYZ = symbols("x y z")
a, b, c = ABC = symbols("a b c")
s = symbols("S1 S2 S3")
t = symbols("C1 C2 C3")
K = symbols("K1 K2 K3")
P9 = x*y*z*(x*x-y*y)*(y*y-z*z)*(z*z-x*x)
P6 = (x*x-y*y)*(y*y-z*z)*(z*z-x*x)
P4 = y*z*(y*y-z*z)
P3 = a*x*(y*y-z*z)+b*y*(z*z-x*x)+c*z*(x*x-y*y)
V = (x-y)*(y-z)*(z-x)


def equal(f, g):
    assert expand(f-g) == 0, factor(f-g)


def grad(f):
    return Matrix([diff(f, w) for w in XYZ])


def monomial_det(degrees, odd, even):
    # Angular part by multilinearity (Cauchy-Binet) with common factorials
    # and signs placed in the frequency part.
    return Matrix([[(odd[i] if d % 2 else even[i])*X**d
                    for d in degrees] for i, X in enumerate(XYZ)]).det()


def check_jet_sums():
    # Build all homogeneous pieces through the expected first nonzero degree.
    # No frequency independence assumption is made: each lesser summand
    # vanishes separately, and at the indicated degree just one remains.
    one = (1,)*3
    zero = (0,)*3
    inputs = [
        (one, zero, P9, (1, 3, 5)),
        (zero, one, P6, (0, 2, 4)),
        ((t[0], 1, 1), (s[0], 0, 0), -s[0]*P4, (0, 1, 3)),
        (t, s, P3.subs(dict(zip(ABC, (t[0]*s[1]*s[2], t[1]*s[2]*s[0],
                                           t[2]*s[0]*s[1])))), (0, 1, 2)),
    ]
    for odd, even, expected, degrees in inputs:
        for ds in combinations(range(sum(degrees)+1), 3):
            if sum(ds) <= sum(degrees):
                equal(monomial_det(ds, odd, even), expected if ds == degrees else 0)
        # Nonzero scalar for positive distinct frequencies.
        vf = Matrix([[k**d for k in K] for d in degrees]).det()
        f = K[0]*K[1]*K[2] if degrees == (1, 3, 5) else 1
        if degrees == (0, 1, 3):
            f = sum(K)
        power = 2 if degrees[-1] >= 4 else 1
        for i, j in combinations(range(3), 2):
            f *= K[j]**power-K[i]**power
        equal(f, vf)
    # Axis derivatives for all triple shifts when S1=0.
    for d in (1, 3):
        row = Matrix([[k**d for k in K], [1]*3, K])
        equal(row.det(), (0 if d == 1 else
                          Matrix([[1]*3, K, [k**3 for k in K]]).det()))
        assert factorial(d) > 0
    print("Signed determinant Taylor terms 3, 4, 6, 9 and axial derivative passed")


def check_cubic():
    H = hessian(P3, XYZ)/2
    coeffs = Poly(H.det(), x, y, z)
    equal(coeffs.coeff_monomial(x**3), a*(b*b-c*c))
    equal(coeffs.coeff_monomial(x*y*y), a*(a*a+b*b-2*c*c))
    equal(P3.subs({a: 1, b: 1, c: 1}), V)
    at = lambda X, Y, Z: grad(P3).subs({x: X, y: Y, z: Z})
    assert at(1, 0, 0) == Matrix([0, -b, c])
    assert at(1, 1, 0) == Matrix([a-2*b, 2*a-b, 0])
    assert at(1, 1, 1) == Matrix([2*(c-b), 2*(a-c), 2*(b-a)])
    Q = x*y*(y*y-z*z)*(x*x-z*z)
    equal(P9+P3.subs({a: 0, b: 0}), z*(x*x-y*y)*(c-Q))
    assert grad(Q).subs({x: 1, y: 1, z: 0}) == Matrix([3, 3, 0])
    equal(P9, V*x*y*z*(x+y)*(y+z)*(z+x))
    print("Cubic contraction and critical directions passed")


def check_ties():
    Q = x*(x*x-y*y)*(x*x-z*z)
    equal(P9, -P4*Q)
    equal(diff(Q, x), 5*x**4-3*x**2*(y*y+z*z)+y*y*z*z)
    assert not simplify(1+2*a/(a-(3*a-5)/(a-3))+8*a/(5*(1-a))) == 0
    T = symbols("T")
    J = (T-x*x)*(T-y*y)*(T-z*z)
    equal(x*diff(P6, x)*diff(J, T).subs(T, x*x),
          P6*x*x*diff(J, T, 2).subs(T, x*x))
    Y, Z = symbols("Y Z")
    change = {y: (Y+Z)/2, z: (Y-Z)/(2*I)}
    equal(P4.subs(change), (Y**4-Z**4)/(8*I))
    equal((y*y-z*z).subs(change), (Y**2+Z**2)/2)
    assert Matrix([[4, 2, 1], [5, 1, 3], [12, 2, 0]]).det() != 0
    for sign in (-1, 1):
        cubic = sum(k*Y**m*Z**n for (m, n), k in
                    Poly(P4.subs({y: 1+Y, z: sign+Z}), Y, Z).terms()
                    if m+n == 3)
        assert hessian(cubic, (Y, Z)).det() != 0
        assert Poly(cubic.subs(Z, 1), Y).discriminant() != 0
    print("Power ties, Euler coefficients and rescaled cubic passed")


if __name__ == "__main__":
    check_jet_sums()
    check_cubic()
    check_ties()
