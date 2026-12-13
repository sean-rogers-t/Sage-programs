"""Independent F4 controls from exterior squares. Run with sage -python."""

from collections import Counter
from itertools import combinations, product

from sage.all import (
    GF, QQ, Polyhedron, PolynomialRing, QuadraticField,
    gcd, matrix, prod, vector
)


def weights(i):
    # Coordinates doubled in the orthonormal frame. Use the exterior
    # squares of 26 (i=3) or 52 (i=2), removing one adjoint summand.
    short = list(product((-1, 1), repeat=4))
    for j in range(4):
        for e in (-2, 2):
            v = [0]*4
            v[j] = e
            short.append(tuple(v))
    long = [a for a in product((-2, 0, 2), repeat=4) if a.count(0) == 2]
    zero = (0,)*4
    adj = short+long+[zero]*4
    base = adj if i == 2 else short+[zero]*2
    c = Counter(tuple(a+b for a, b in zip(x, y))
                for x, y in combinations(base, 2))
    c.subtract(adj)
    assert min(c.values()) >= 0
    assert sum(c.values()) == {2: 1274, 3: 273}[i]
    return {k: v for k, v in c.items() if v}


def simple(a):
    d = a[0]
    x, y, z = [(b+d)//2 for b in a[1:]]
    return (x, x+y, x+y+z, d)


def faces(i, W):
    m = {simple(a): v for a, v in W.items()}
    P = Polyhedron(vertices=list(m))
    vol = P.volume()*24
    assert vol == {2: 5568, 3: 1392}[i]
    assert tuple(P.f_vector()) == (1, 96, 288, 240, 48, 1)
    assert Counter(h.b() for h in P.inequalities()) == {5-i: 24, 6-i: 24}
    for j, h, vertices, volume in (
        (0, 5-i, 8 if i == 2 else 12, 24 if i == 2 else 20),
        (3, 6-i, 12 if i == 2 else 8, 40 if i == 2 else 6),
    ):
        Q = Polyhedron(vertices=[a[:j]+a[j+1:] for a in m if a[j] == h])
        assert Q.n_vertices() == vertices and Q.volume()*6 == volume
    counts = Counter()
    for face in P.faces(2):
        a, b = face.ambient_Hrepresentation()
        assert gcd(matrix([list(a.A()), list(b.A())]).minors(2)) == 1
        n = len(face.ambient_V_indices())
        layers = [c for t, c in m.items() if all(
            l.b()+sum(x*y for x, y in zip(l.A(), t)) == 0 for l in (a, b))]
        if n == 3:
            assert sorted(layers) == [1]*3
        else:
            assert a.b() != b.b()
            assert sorted(layers) == [1]*(5 if i == 2 else 4)
        counts[n] += 1
    assert counts == {3: 96, 4: 144}
    h = 5-i
    terms = {(d-h, c-d-h, 2*b-c-h): multiplicity
             for (a, b, c, d), multiplicity in m.items() if a == h}
    expected = {}
    for t in product((-1, 0, 1), repeat=3):
        if i == 2 and t.count(0) in (0, 2):
            expected[t] = 1
        if i == 3 and t.count(0) == 1:
            expected[t] = 1
    if i == 3:
        expected[(0, 0, 0)] = 2
    assert terms == expected
    print(i, 'polytope', vol, 'ridge smoothness and C3 face checked')


def layers(i, W):
    R = PolynomialRing(QQ, names=('X', 'Y', 'Z'))
    X, Y, Z = R.gens()
    F = R.fraction_field()
    A, B, C = [F(t)+1/F(t) for t in R.gens()]

    def row(j):
        return sum(m*prod(F(t)**(k+int(i)-4)
                          for t, k in zip(R.gens(), (a, b-a, c-b)))
                   for (a, b, c, d), m in
                   ((simple(key), val) for key, val in W.items()) if d == 6-i-j)

    if i == 3:
        assert row(0) == (1+X)*(1+Y)*(1+Z)
        assert row(1) == A*B+B*C+C*A+2*(A+B+C)+5
        print('3 cubic base and next layer checked')
        return
    f, g, h = [row(j) for j in range(3)]
    assert f == A*B+B*C+C*A+A+B+C+3
    K = QuadraticField(-3, 'b')
    r = (1+K.gen())/2
    for y, z in product((r, 1/r), repeat=2):
        def at(p):
            return p.numerator()(-1, y, z)/p.denominator()(-1, y, z)
        assert not at(g)
        assert [at(g.derivative(a)) for a in (Y, Z)] == [0, 0]
        assert at(f.derivative(X).derivative(X)) == -6
        assert at(g.derivative(X))**2/6+2*at(h) == -1/(2*y*z)
    print('2 quadratic base coefficient checked')


def width(i, W):
    # Different prime and different orbit of directional tests.
    data = {
        2: ([450, 175, 361, 421], [122, 348, 79, 454], 488),
        3: ([500, 206, 356, 212], [134, 386, 323, 116], 409),
    }
    b, c, r = data[i]
    K = GF(503)
    R = PolynomialRing(K, 't')
    t = R.gen()
    h = 6-i

    def test(v):
        terms = [(a, K(m)*prod(K(z)**k for z, k in zip(v, a)))
                 for a, m in W.items()]
        return matrix(R, 4, 4, lambda j, k:
                      sum(m*a[j]*a[k]*t**(a[0]+h)
                          for a, m in terms if a[j]*a[k])).det()

    p = test(b)
    assert p.degree() == 8*h and p[0] and p.is_irreducible()
    q = test(c)
    assert not q(r) and q.derivative()(r)
    S = [vector(K, [int(j == k) for j in range(4)]) for k in range(4)]
    S += [vector(K, v) for v in product((-1, 1), repeat=4)]
    assert matrix(K, [(a.column()*a.row()).list() for a in S]).rank() == 10
    print(i, 'B-normal full width', 8*h, 'and smooth reduction checked at 503')


def axis(i, W):
    # Use squared tail entries. One chart on distinct squares, one
    # chart allowing any coincidence of squares, plus endpoint strata.
    R = PolynomialRing(QQ, names=('x', 'u', 'v', 'w'))
    x, u, v, w = R.gens()

    def cos(z, k):
        if not k:
            return 1
        a, b = 2, z
        for _ in range(1, k):
            a, b = b, z*b-a
        return b

    f = sum(m*prod(cos(z, k) for z, k in zip(R.gens(), a))
            for a, m in W.items() if min(a) >= 0)
    g = f.derivative(x)
    j = (x*x-4)*g.derivative(x)+x*g
    A = PolynomialRing(QQ, 'a')
    a = A.gen()
    p = A(j(a, 2, 2, 2))
    assert p.degree() == 6-i and p.is_irreducible()
    assert p.gcd((a*a-4)*A(g(a, 2, 2, 2))*A(f.derivative(u)(a, 2, 2, 2))).degree() == 0
    K = A.quotient(p.monic())
    y = K((a*a-4)*A(g(a, 2, 2, 2))**2)
    mu = y.minpoly()
    assert mu.degree() == p.degree() and mu[0]

    def squares(h):
        result = R.zero()
        while h:
            key = max(h.dict())
            b, c, d, e = key
            assert c >= d >= e and (c-d) % 2 == (d-e) % 2 == 0
            t = h.dict()[key]*x**b
            result += t*u**((c-d)//2)*v**((d-e)//2)*w**e
            h -= t*(u*u+v*v+w*w)**((c-d)//2)*(
                u*u*v*v+v*v*w*w+w*w*u*u)**((d-e)//2)*(u*v*w)**e
        return result

    for h, free in [(f(x, u, 2, 2), [u]), (f(x, u, v, 2), [u, v]),
                    (f(x, u, u, v), [u, v]), (squares(f), [u, v, w])]:
        g = h.derivative(x)
        I = R.ideal([(x*x-4)*g.derivative(x)+x*g]+[
            t.derivative(z) for t in (h, g) for z in free])
        B = list(I.groebner_basis(algorithm='libsingular:std'))
        if B == [R.one()]:
            continue
        for z in free:
            B.remove(z)
        assert len(B) == 1
        p = A(B[0](a, 0, 0, 0))
        value = (a*a-4)*A(g(a, 0, 0, 0))**2
        assert p.gcd(A(mu(value))).degree() == 0
    print(i, 'four axial competitor charts excluded over QQ')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for i in (2, 3):
        W = weights(i)
        faces(i, W)
        layers(i, W)
        width(i, W)
        axis(i, W)
