"""Exact derivative and Hessian controls for A_STRICT_DEFORM_EARLY_REVIEW.md."""
from itertools import permutations

import sympy as s


def cycles():
    n = 4
    B = s.Matrix(n, n, s.symbols("b:16"))
    b2 = B**2

    def derivative(f, j):
        return sum(f.diff(B[a, b]) * ((b2[a, j] if b == j else 0) - B[a, j]*B[j, b])
                   for a in range(n) for b in range(n))

    def pair(i, j):
        return B[i, j]*B[j, i]

    def tri(i, j, k):
        return B[i, j]*B[j, k]*B[k, i]

    for i, j, k, t in permutations(range(n)):
        expected = ((B[i, i]-B[j, j])*tri(i, j, k) + pair(i, k)*pair(j, k)
                    - pair(i, j)*pair(j, k) + B[i, t]*B[t, j]*B[j, k]*B[k, i])
        assert s.expand(derivative(tri(i, j, k), j)-expected) == 0

    # Independent derivation of the complete repeated fourth derivative.
    # Keep the columns initially equal to the standard basis and take
    # exp(X_i B)e_i through second order in each of the two variables.
    x, y = s.symbols("x y")
    den = s.eye(n)
    for j, z in ((0, x), (1, y)):
        den[:, j] += z*B[:, j]+z*z*b2[:, j]/2
    d = (den[0, 0]*den[1, 1]-den[1, 0]*den[0, 1]).expand()
    # Use ordinary logarithmic derivatives before substitution at zero.
    log = s.log(d)
    lhs = -log.diff(x, x, y, y).subs({x: 0, y: 0})
    rhs = derivative(derivative(pair(0, 1), 0), 1)
    assert s.expand(lhs-rhs) == 0


def cubic():
    a, b, x, y = s.symbols("a b x y")
    f = a*(x**3-3*x*y**2)+b*(3*x**2*y-y**3)
    h = s.hessian(f, [x, y])
    assert h.trace() == 0
    assert s.expand(h.det()+36*(a*a+b*b)*(x*x+y*y)) == 0
    assert h[1, 1].subs({b: 0, x: 0}) == 0
    assert h[0, 1].subs({b: 0, x: 0}) == -6*a*y


def schur():
    p, t, q, e = s.symbols("p t q e", nonzero=True)
    a, b, c, d = s.symbols("a b c d")
    xx, xy = p+e*a, q+e*b
    ky, kx = t+e*d, c+e*b
    inv = kx/xx
    comp = ky-kx*xy/xx
    assert s.cancel(inv.diff(e).subs(e, 0)-b/p+c*a/p**2) == 0
    assert s.cancel(comp.diff(e).subs(e, 0)-d+(c+q)*b/p-c*q*a/p**2) == 0


if __name__ == "__main__":
    cycles()
    cubic()
    schur()
    print("24 directed triangle equations, full fourth derivative, cubic Hessian and block variations passed.")
