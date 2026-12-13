"""Exact tests for F4_DUAL_REVIEW.md. Run with Python 3 and SymPy.

Use the independent Freudenthal recursion from audit_f4_joint_review.
No coefficients or outputs from the affine-rigidity checker are imported.
"""
from collections import Counter
from itertools import product

import sympy as s
from sympy.matrices.normalforms import smith_normal_form

from audit_f4_joint_review import SIMPLE, coordinates, weights


def equal(a, b):
    assert s.cancel(a - b) == 0, s.factor(a - b)


def corner():
    x, v, h, S, T = s.symbols("x v h S T")
    theta = (x + 1) / (x + 2)
    u = v * x
    E = h + u / 2 + v - u * S - v * T
    Ep = theta * (2 * h + 2 * v * (1 - T) + u * (1 - S))
    equal(Ep-E, (2*theta-1)*(h+u/2+v*(1-T)) + (1-theta)*u*S)

    # Solve for both first-layer amplitudes using the actual plane
    # weights and the transported conormal. Do not substitute E/D**2.
    beta = s.Matrix([[1, 0], [-1, 2]]) / 2
    R = s.Matrix([[1, 1], [1, -1]]) / s.sqrt(2)
    lam = beta * s.Matrix([u, v])
    nu = beta.T.inv() * s.Matrix([v, -u])
    ell = s.sqrt(2) * theta

    def curvature(top, kernel, b):
        layer = s.Matrix.hstack(top-beta[:, 0], top-beta[:, 1])
        p = s.diag(*(layer.T * kernel))
        Z = ((layer * p).inv() * (-b*top)).applyfunc(s.factor)
        var = s.Matrix([s.Rational(1, 4), s.Rational(2, 5)])
        H = s.factor(var.dot(Z))
        dH = s.factor(var.dot(p*Z))
        return s.factor(b*dH/H**2)

    A = u + v
    left = curvature(lam, nu, 1)
    right = curvature(ell*R*lam, R*nu, ell)
    equal(left, -20*v*x**2*(A-1)*(5*x+8)/(5*x**2-8)**2)
    equal(right, -5*v*x**2*(A-1)*(x+2)*(4*x+5)/((x+1)*(2*x**2-5)**2))
    equal(left-right, 5*v*x**2*(A-1)*(x**2-2)*(4*x**2+9*x+8)*(5*x**2+18*x+10)
          / ((x+1)*(2*x**2-5)**2*(5*x**2-8)**2))
    print("Transported plane Hessian and endpoint gap passed")


def b3_stationary():
    x, m, w = s.symbols("x m w")
    n, c = 2*m+5, (m+2)*(m+3)
    U = x**5*w**2-1-n*(n*n-1)*w*(x**4-x)/24+n*(n*n-9)*w*(x**3-x**2)/8

    def D(p):
        return s.expand(x*p.diff(x)+m*w*p.diff(w))

    V = s.expand((x-1)*D(U)-(m*(x-1)+5*x)*U)
    res = s.resultant(V, D(V), w)
    y = x+1/x
    q = c*(y**2-4)+6*y+8
    expected = -s.prod(m+i for i in range(6))*n**2*x**9*(x-1)**6*q/36
    equal(res, expected)
    equal(36-4*c*(8-4*c), (4*c-4)**2+20)
    # Compare with the symmetric-power generating series at the two pins.
    y, t = s.symbols("y t")
    f = (1+t)/((1-t)**4*(1-y*t+t**2))
    equal(f.diff(y).subs(y, -2), t/((1-t)*(1-t**2)**3))
    equal(f.diff(y).subs(y, 2), t*(1+t)/(1-t)**8)
    print("Centered B3 stationary resultant and exceptional pins passed")


def changed_pin():
    top, W = weights((1, 1, 1, 0), None, 2)
    L = top[0]
    assert L == 9 and len(W) == 587
    terms = Counter()
    for w, m in W.items():
        degree, e, _, _ = coordinates(w, True)
        j = int(L-degree)
        for k in range(10-3*j):
            terms[j, k] += m*s.I**(int(2*e) % 4)*e**k/s.factorial(k)
    assert all((j+k) % 2 == 1 for (j, k), c in terms.items() if c)
    assert [terms[i] for i in [(0, 5), (1, 0), (1, 2)]] == [16*s.I, 7, -14]
    z, q = s.symbols("z q")

    # Strip r**(-L) only after differentiating. Substitute r=z*q**3.
    def moment(a, b):
        return s.expand(sum(c*(L-j)**a*s.ff(k, b)*z**j*q**(3*j+k-b)
                            for (j, k), c in terms.items() if k >= b))

    radial, angular = moment(1, 0), moment(0, 1)
    det = s.expand(moment(2, 0)*moment(0, 2)-moment(1, 1)**2)
    assert all(det.coeff(q, j) == 0 for j in (0, 1, 2, 3, 4, 5, 7))
    equal(det.coeff(q, 6), -1792*z*(7*z-80*s.I))
    z0 = 80*s.I/7
    equal((angular.coeff(q, 4)/radial.coeff(q, 3)).subs(z, z0), -s.Rational(3, 8))
    print("Changed pin at L=9, including determinant and slope, passed")


def minimal():
    rows = s.Matrix([[2, -2, 0, 0], [0, 0, 2, 2], [0, 0, 2, -2]])
    M = rows*s.Matrix(SIMPLE).inv()
    assert all(i.is_integer for i in M)
    A = smith_normal_form(M, domain=s.ZZ)
    assert [abs(A[i, i]) for i in range(3)] == [1, 2, 2]
    _, W = weights((0, 0, 0, 1))
    assert sum(W.values()) == 26
    X = s.Symbol("X")
    for eta, delta in product((1, -1), repeat=2):
        char = 0
        for (a, b, h, k), m in W.items():
            p = a % 2
            assert b % 2 == h % 2 == k % 2 == p
            char += m*eta**p*X**((a+b)//2)*delta**(((h+k)//2-p) % 2)
        coeff = 2+eta*(1+delta)**2
        equal(char, 2+4*delta+2*eta*(1+delta)**2+coeff*(X+1/X))
        derivative = X*char.diff(X)
        equal((X*derivative.diff(X)).subs(X, s.I), 0)
        equal((derivative**2).subs(X, s.I), -4*coeff**2)
        assert 2*coeff**2 <= 72
    # Minimal axis and one transverse curvature from the full character.
    c = (s.sqrt(3)-1)/2
    t = c+s.I*s.sqrt(1-c*c)

    def axial(i, j=0):
        moment = sum(m*X**w[0]*s.Rational(w[0], 2)**i*s.Rational(w[1], 2)**j
                     for w, m in W.items())
        return s.simplify(moment.subs(X, t))

    T, H, dH = axial(1), axial(0, 2), axial(1, 2)
    assert not s.simplify(axial(2))
    assert s.simplify(T**2+36+24*s.sqrt(3)) == 0
    assert s.simplify(T*dH/H**2+(1+s.sqrt(3))/2) == 0
    print("Minimal four fixed components, axial norm and transverse curvature passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    corner()
    b3_stationary()
    changed_pin()
    minimal()
