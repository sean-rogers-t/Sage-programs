"""Exact F4 fundamental monodromy certificates. Run with sage -python.

The widths are checked over a prime field.  The fold separation and
boundary coefficient calculations are over the rationals.
"""
from sage.all import (QQ, GF, WeylCharacterRing, PolynomialRing, matrix,
                      vector, prod, diagonal_matrix)
from itertools import combinations, product

P = PolynomialRing(QQ, names=("x", "u", "v", "w"))
x, u, v, w = P.gens()
A = PolynomialRing(QQ, "a")
a = A.gen()
SIMPLE = matrix(QQ, [[0, 0, 0, 1/2], [1, 0, 0, -1/2],
                     [-1, 1, 0, -1/2], [0, -1, 1, -1/2]])
WIT = {2: ([934, 902, 116, 429], [666, 149, 673, 392], 834),
       3: ([582, 28, 812, 524], [926, 787, 482, 140], 727)}


def weights(i):
    ring = WeylCharacterRing("F4", style="coroots")
    ch = ring(ring.fundamental_weights()[i])
    out = {tuple(2*vector(mu)): mult for mu, mult in ch.weight_multiplicities().items()}
    assert (len(out), sum(out.values())) == {2: (409, 1274), 3: (145, 273)}[i]
    return out


def width(i, weights):
    F = GF(1009)
    R = PolynomialRing(F, "s")
    s = R.gen()
    inv = SIMPLE.inverse()/2
    ww = [(tuple(inv*vector(QQ, b)), m) for b, m in weights.items()]
    h = 5-i
    assert all(abs(b[0]) <= h for b, _ in ww)
    squares = []
    for j, k in combinations(range(4), 2):
        for sign in [-1, 1]:
            t = [0]*4
            t[j], t[k] = 1, sign
            squares.append([t[r]*t[c] for r in range(4) for c in range(r+1)])
    assert matrix(QQ, squares).rank() == matrix(F, squares).rank() == 10
    def section(vals):
        terms = [(tuple(map(int, b)), F(m)*prod(F(z)**int(j) for z, j in zip(vals, b)))
                 for b, m in ww]
        return matrix(R, 4, 4, lambda j, k: sum(
            c*b[j]*b[k]*s**(h+b[0]) for b, c in terms if b[j]*b[k])).det()
    one, two, root = WIT[i]
    D = section(one)
    assert D.degree() == 8*h and D[0] and D.is_irreducible()
    D = section(two)
    assert not D(root) and D.derivative()(root)
    print(i, "full irreducible width", 8*h, "smooth rational reduction", root)


def cheb(q, degree):
    return (1, q, q*q-2, q**3-3*q, q**4-4*q*q+2)[int(degree)]


def character(weights):
    assert all(weights.get(tuple(abs(j) for j in b)) == m for b, m in weights.items())
    return sum(m*prod(cheb(q, j) for q, j in zip(P.gens(), b))
               for b, m in weights.items() if min(b) >= 0)


def elementary_tail(f):
    """Express symmetric f in u,v,w using elementary coordinates instead."""
    original = f
    r = P.zero()
    while f:
        key = max(f.dict())
        i, j, k, l = key
        assert j >= k >= l
        term = f.dict()[key]*x**i
        r += term*u**(j-k)*v**(k-l)*w**l
        f -= term*(u+v+w)**(j-k)*(u*v+v*w+w*u)**(k-l)*(u*v*w)**l
    assert r(x, u+v+w, u*v+v*w+w*u, u*v*w) == original
    return r


def equations(f):
    g = f.derivative(x)
    return g, (x*x-4)*g.derivative(x)+x*g


def axis(i, f):
    q = A(f(a, 2, 2, 2))
    g = q.derivative()
    j = (a*a-4)*g.derivative()+a*g
    assert j.degree() == 6-i and j.is_irreducible()
    assert j.gcd((a*a-4)*g*A(f.derivative(u)(a, 2, 2, 2))).degree() == 0
    # Squared nonzero critical values form one separable orbit of full size.
    from sage.all import NumberField
    K = NumberField(j.monic(), "p")
    z = K.gen()
    target = ((z*z-4)*g(z)**2).minpoly()
    assert target.degree() == j.degree() and target[0]
    print(i, "squared axial value polynomial", target)

    # Endpoints of the tail are made +2 by even simultaneous sign changes
    # including the axial variable as needed. For three free entries,
    # use elementary coordinates on the distinct locus and merged
    # coordinates for the two collision types.
    cases = [(f(x,u,2,2), [u]), (f(x,u,v,2), [u,v]),
             (elementary_tail(f), [u,v,w]), (f(x,u,v,v), [u,v]),
             (f(x,u,u,u), [u])]
    for h, free in cases:
        g, j = equations(h)
        I = P.ideal([j]+[b.derivative(t) for b in (h, g) for t in free])
        # The derivative ideals in these five charts are either the unit
        # ideal or supported on the axis u=v=w=0 in the free variables.
        G = list(I.groebner_basis(algorithm="libsingular:std"))
        if G == [P.one()]:
            continue
        assert all(z in G for z in free)
        pol = [A(b(a,0,0,0)) for b in G if b(a,0,0,0)]
        assert len(pol) == 1 and pol[0].degree() > 0
        y = (a*a-4)*A(g(a,0,0,0))**2
        assert pol[0].gcd(A(target(y))).degree() == 0
    print(i, "all five competitor charts excluded over QQ")


def layers(i, weights):
    # coefficient of t_1^(j/2) in terms of the other three
    # half-coordinate cosine sums u,v,w.
    def row(j):
        return sum(m*prod(cheb(q, k) for q, k in zip((u,v,w), b[1:]))
                   for b,m in weights.items() if b[0] == j and min(b[1:]) >= 0)
    tail = [b*b-2 for b in (u,v,w)]
    e1 = sum(tail)
    e2 = sum(b*c for b,c in combinations(tail, 2))
    if i == 2:
        assert row(4) == e2+e1+3 and row(3) == u*v*w*(e1+1)
        assert row(2)(0,0,3,1) == row(2)(0,0,1,3)  # interchangeable positions
        # u=0 and v^2=w^2=3. Evaluate using a quadratic field.
        from sage.all import QuadraticField
        b = QuadraticField(3, "b").gen()
        for c in (b,-b):
            assert row(2)(0,0,b,c) == 1
            assert row(3).derivative(u)(0,0,b,c)**2 == 9
            assert row(4).derivative(u,2)(0,0,b,c) == 6
        assert 1-QQ(9)/12 == QQ(1)/4
    else:
        assert row(3) == u*v*w and row(2) == e2+2*e1+5
        assert row(2)(0,0,0,w) == 5-2*w*w
    print(i, "boundary coefficients passed")


if __name__ == "__main__":
    for i in (2, 3):
        wts = weights(i)
        width(i, wts)
        axis(i, character(wts))
        layers(i, wts)
