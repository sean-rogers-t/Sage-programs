"""Independent exact controls for A_WALL_EXTERIOR.md.

Run python tools/check_a_wall_exterior.py from borel. Character checks use
interlacing weights rather than the exterior alternant expansion.
"""

from itertools import accumulate, product
from math import comb

import sympy as sp

from check_a_wall_signs import weights
from check_a_strict_parity_four import det


def check_minors(size, gap):
    """Actual shifted exponents with repeated-node polynomial gcd."""
    nodes = list(accumulate([gap] + [gap, gap] * (size-2) + [2, 4, 6]))
    assert len(nodes) == 2*size

    def confluent(rows, p, q, moved=None):
        I, J = list(range(p)), list(range(q))
        if moved == 0:
            I[-1] += 1
        if moved == 1:
            J[-1] += 1
        return det([[comb(v, i) for i in I] +
                    [(-1)**v * comb(v, j) for j in J] for v in rows])

    for k in range(2*size+1):
        value = confluent(nodes, 2*size-k, k)
        if abs(k-size) <= 2:
            assert bool(value) == (abs(k-size) == 2)

    for i, old in enumerate(nodes):
        new = [0] + nodes[:i] + nodes[i+1:]
        assert not confluent(new, size, size)
        if i == 0:
            for a in (-1, 1):
                assert confluent(new, size+a, size-a)
            for a in (0, 1):
                assert confluent(new, size, size, a)
    return len(nodes)


def F(z, x, y):
    P, Q = len(x), len(y)
    a, b = sp.Rational(1, P*(P**2-1)), sp.Rational(1, Q*(Q**2-1))
    u, w = x.dot(x), y.dot(y)
    return (z**4-6*z**2*(a*u+b*w)
            -4*z*(a*sum(t**3 for t in x)-b*sum(t**3 for t in y))
            +3*a*u**2/P+3*b*w**2/Q-6*(P*Q-1)*a*b*u*w)


def centered(X):
    mean = sum(X)/len(X)
    return mean, sp.Matrix([x-mean for x in X])


def check_character(size):
    """GL labels 1,1,1,0,...,0. The full Schur shape is (3,2,1)."""
    n = 2*size+1
    series = weights((3,2,1)+(0,)*(n-3))
    active = [(w, mult*(-1)**sum(w[size:-1])) for w, mult in series.items()]
    rows = [[(sp.Matrix([n*i-6 for i in w]), m)
             for w, m in active if w[-1] == a] for a in range(4)]
    # Variables here are n times the logarithms, centered in SL_n.
    assert all(sum(m for _, m in row) == 0 for row in rows)
    gradients = [sum((m*v for v, m in row), sp.zeros(n, 1)) for row in rows]
    N = sp.Matrix([1]*size+[-1]*size+[0])
    assert gradients[0].is_zero_matrix and gradients[1][0] != 0
    assert all(g == g[0]*N for g in gradients)
    E = sp.zeros(n,1)
    E[-1] = 1
    H1 = sum((m*v*v.T for v, m in rows[1]), sp.zeros(n))
    assert H1*E == (n-6)*gradients[1] and H1.rank() >= 2

    # Recover the fourth spatial jet independently on active directions.
    rows0 = [(tuple(map(int, v)), m) for v, m in rows[0]]
    coef = None
    for s in range(6):
        d = ([1]*size+[0]*(size+1) if not s else
             [(i**(s%3+1)+3*i*s+s*s) % 11-5 for i in range(n)])
        arr = [(sum(i*j for i,j in zip(v, d)),m) for v,m in rows0]
        for k in range(1,4):
            assert sum(m*z**k for z,m in arr) == 0
        fourth = sum(m*z**4 for z,m in arr)
        if coef is None:
            assert fourth
            coef = fourth
        z1, x = centered(sp.Matrix(d[:size]))
        z2, y = centered(sp.Matrix(d[size:-1]))
        assert fourth == coef*F(z1-z2, x, y)
    return len(series)


def centered_matrix(p):
    return sp.eye(p)-sp.ones(p)/p


def check_hessian(p, q):
    """Compare (2) with direct differentiation in independent raw slots."""
    z = sp.Symbol("z")
    X = sp.Matrix(sp.symbols(f"x:{p}"))
    Y = sp.Matrix(sp.symbols(f"y:{q}"))
    A, B = centered_matrix(p), centered_matrix(q)
    x, y = A*X, B*Y
    a, b = sp.Rational(1,p*(p*p-1)), sp.Rational(1,q*(q*q-1))
    h = p*q-1
    u,w = x.dot(x),y.dot(y)
    M = sp.zeros(1+p+q)
    ix, iy = slice(1,p+1), slice(1+p,1+p+q)
    M[0,0] = z*z-a*u-b*w
    M[ix,0] = -a*(2*z*x + A*x.multiply_elementwise(x))
    M[iy,0] = -b*(2*z*y - B*y.multiply_elementwise(y))
    M[iy,ix] = -2*h*a*b*y*x.T
    M[0,ix], M[0,iy], M[ix,iy] = M[ix,0].T, M[iy,0].T, M[iy,ix].T
    M[ix,ix] = a*((-z*z+u/p-h*b*w)*A+2*x*x.T/p-2*z*A*sp.diag(*x)*A)
    M[iy,iy] = b*((-z*z+w/q-h*a*u)*B+2*y*y.T/q+2*z*B*sp.diag(*y)*B)
    direct = sp.hessian(F(z,x,y), [z,*X,*Y])
    assert all(sp.expand(hij-12*mij) == 0 for hij,mij in zip(direct,M))


def check_elimination():
    P,Q,p,q,D = sp.symbols('P Q p q D')
    h = P*Q-1
    X,Y = 1+1/p,1-1/q
    assert sp.expand(P*p*p-X**2*p*p-((P-1)*p*p-1-2*p)) == 0
    assert sp.expand(Q*q*q-Y**2*q*q-((Q-1)*q*q-1+2*q)) == 0
    assert sp.expand(Q*q*(2-(P-2)*p)+P*p*(2+(Q-2)*q)
                     -2*p*q*(Q*X-P*Y)) == 0
    assert sp.expand((P-P*D/Q)*(Q-Q*D/P)-D*(P-1)*(Q-1)
                     -(1-D)*(P*Q-D)) == 0
    assert sp.expand(h*h-(P*P-1)*(Q*Q-1)-(P-Q)**2) == 0
    h = 2*Q-1
    R = 2+(Q-2)*q
    f = 2*(Q*Q-1)*(q-1)+h*q*R
    g = (h+3)*(Q+1)+(Q-4)*(Q+1)*q-(Q*Q-1+h)*q*q
    U = ((Q-1)*q*q+2*q-1)/h
    assert sp.cancel(g-(Q+1)*(h*(1-U-q*q/(Q+1))+R)) == 0
    a,b,c = sp.Poly(f,q).all_coeffs()
    d,e,k = sp.Poly(g,q).all_coeffs()
    mat = sp.Matrix([[a,b,c,0],[0,a,b,c],[d,e,k,0],[0,d,e,k]])
    assert sp.factor(mat.det()) == -2*Q**3*(Q+1)**3*(2*Q-1)*(5*Q-1)


if __name__ == "__main__":
    check_elimination()
    print("Scalar rank identities and univariate Sylvester determinant passed.")
    count = sum(check_minors(i, g) for i,g in product(range(2,8), [1,3,5]))
    print(f"Checked {count} changed confluent minors including common nodes.")
    for p,q in [(2,2),(2,3),(3,3),(3,4)]:
        check_hessian(p,q)
    print("Symbolic Hessian blocks verified in four sizes.")
    print("Independent interlacing characters by weight counts:",
          [check_character(size) for size in range(2,6)])
