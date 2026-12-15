"""Local checks for E6_ALL_GLOBAL_REVIEW.md. Run with Python 3 and SymPy."""
from itertools import combinations, product
from math import gcd, prod

from sympy import Matrix, Poly, cancel, symbols

p = 37
signs = [s for s in product((-1, 1), repeat=5) if prod(s) == 1]


def quotient():
    # Twice the exponent map on E6 simple roots. Check without triality.
    B = Matrix([[-1, 0,  2,  0, -2, 1], [1,  0, -2,  2, -2, 1],
                [ 1, 2,  0, -2,  0, 1], [1, -2,  0,  0,  0, 1],
                [-1, 0,  0,  0,  0, 1]])
    assert B * Matrix([2, 2, 3, 4, 3, 2]) == Matrix.zeros(5, 1)
    assert gcd(*(int(B[:, I].det()) for I in combinations(range(6), 5))) == 16
    assert all(len({x % 2 for x in B[:, j]}) == 1 for j in range(6))
    edges = [(0, 2), (2, 3), (1, 3), (3, 4), (4, 5)]
    box = [range(m+1) for m in (1, 2, 2, 3, 2, 1)]  # highest root
    layer = [tuple(B*Matrix(x)) for x in product(*box)
             if x[0]+x[5] == 1 and
             sum(t*t for t in x) - sum(x[i]*x[j] for i, j in edges) == 1]
    assert sorted(layer) == signs
    print("Quotient index 16 in Z^5, all sixteen doubled D5 weights")


def inv(a):
    return pow(int(a), -1, p)


def data(z, U):
    assert U and (U*U - prod(z)) % p == 0
    m = [prod(t for t, e in zip(z, s) if e == 1)*inv(U) % p for s in signs]
    S = Matrix(signs)
    return m, (2*S.T*Matrix(m)) % p, (S.T*Matrix.diag(*m)*S) % p


def section():
    # Cocharacter e1+e2. Test at all nonzero residues, well beyond degree 8.
    X = symbols("X")
    f = Poly(33*X**8 + 21*X**7 + 4*X**6 + 7*X**5 +
             25*X**3 + 11*X**2 + 12*X + 16, X, modulus=p)
    for t in range(1, p):
        _, _, H = data((2*t, 29*t, 18, 30, 15), 14*t)
        assert (t**4*H.det() - f.eval(t)) % p == 0
    x = a = Poly(X, X, modulus=p)
    for k in range(1, 9):
        a = (a**p).rem(f)
        if k == 4:
            assert f.gcd(a-x).degree() == 0
    assert a == x
    print("Irreducible degree-eight root section over F_37")


def fold():
    z, U = (6, 10, 19, 14, 22), 8
    m, c, H = data(z, U)
    v = Matrix([7, 33, 15, 18, 6])
    assert c.dot(v) % p == 1 and not any(H*v % p)
    assert any(H.adjugate() % p)
    assert sum(t*w**3 for t, w in zip(m, Matrix(signs)*v)) % p == 10
    a = prod(x+1 for x in z) * inv(U) % p
    b = prod(x-1 for x in z) * inv(U) % p
    u = Matrix([(x-1)*inv(x+1) % p for x in z])
    g, h = (a-b)*inv(a+b) % p, (1-2*a*u.dot(v)) % p
    assert (a, b, g, h) == (16, 30, 19, 21)
    rows = []
    for x, y, t in zip(c, v, u):
        assert (a*t+b*inv(t)-x) % p == 0
        d = 2*g*x*y-(g+h)
        assert d % p and (d*(2*a*t-x)-2*y*(x*x-4*a*b)+(1+g*h)*x) % p == 0
        rows.append([x*x*y*y, x*x, x*y, y*y, 1])
    assert Matrix(rows).det() % p == 1
    print("Smooth fold, normalized cubic 10 and reconstruction minor 1")


def identity():
    x, y, g, h, Q = symbols("x y g h Q")
    A = 2*g*x*y-g-h
    B = 2*y*(x*x-Q)-(1+g*h)*x
    L = Q/(1-g*g)
    rhs = (-4*x**4*y*y + 4*x**3*y + 4*(Q+L)*x*x*y*y
           -(1-h*h)*x*x - 4*Q*x*y - 4*Q*L*y*y - L*(g+h)**2)
    assert cancel((A*A*(x*x-Q)-B*B)/(1-g*g) - rhs) == 0
    print("Recovery identity over Q")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    quotient()
    section()
    fold()
    identity()
