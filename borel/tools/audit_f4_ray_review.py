"""Independent determinant and angular tests for F4_RAY_REVIEW.md.

Run with sage -python tools/audit_f4_ray_review.py from the borel directory.
No repository modules, character tables or imported test data are needed.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product

from sage.all import GF, QQ, ZZ, PolynomialRing, matrix, prod, vector


def signed_units(n):
    return [tuple(s * int(i == j) for i in range(n))
            for s in (-1, 1) for j in range(n)]


def directions(n):
    """Signed coordinate pairs span the full symmetric square by their squares."""
    u = signed_units(n)
    pairs = [tuple(a + b for a, b in zip(v, w)) for v, w in combinations(u, 2)
             if sum(a * b for a, b in zip(v, w)) == 0]
    assert matrix([[v[i] * v[j] for i in range(n) for j in range(i+1)]
                   for v in pairs]).rank() == n * (n+1) // 2
    return pairs


def exterior_square(A):
    return Counter(tuple(a + b for a, b in zip(v, w))
                   for v, w in combinations(A.elements(), 2))


def characters():
    """Characters in simple-root coordinates, from roots and exterior squares."""
    basis = matrix(QQ, [[0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 0, 1],
                        [1, -1, -1, -1]])
    basis[3, :] = basis[3, :] / 2
    gram = basis * basis.transpose()
    C = matrix(ZZ, 4, 4, lambda i, j: 2 * gram[i, j] / gram[i, i])
    inv = basis.inverse()

    def coords(v):
        return tuple(vector(ZZ, vector(QQ, v) * inv))

    long = Counter(map(coords, directions(4)))
    short = Counter(map(coords, signed_units(4)))
    short.update(coords([QQ(a) / 2 for a in v]) for v in product((-1, 1), repeat=4))
    roots = long + short
    pos = [v for v in roots if min(v) >= 0]
    assert len(pos) == 24
    adj = roots + Counter({(0,) * 4: 4})
    small = short + Counter({(0,) * 4: 2})
    reps = [adj, exterior_square(adj), exterior_square(small), small]
    for rep in reps[1:3]:
        rep.subtract(adj)
        assert min(rep.values()) >= 0
    weights = C.inverse().transpose()
    rho = sum(weights.rows())
    for i, rep in enumerate(reps):
        lam = weights[i]
        dim = prod(((rho + lam) * gram * vector(v)) / (rho * gram * vector(v))
                   for v in pos)
        assert dim == sum(rep.values()) == (52, 1274, 273, 26)[i]
        assert rep[tuple(lam)] == 1
        assert all(min(lam-vector(v)) >= 0 for v in rep)
    return C, pos, list(map(lambda A: +A, reps))


def angular(C, i, v):
    """Inactive weight exponents. Use doubled spin coordinates at node 4."""
    a, b, c, d = C * vector(v)
    return {1: (b+c+d, b+c, b), 2: (a, c+d, d), 3: (d, a+b, a),
            4: (2*a+2*b+c, 2*b+c, c)}[i]


def radial(C, pos, reps):
    """Compare root layers with the exact fundamental characters."""
    L = PolynomialRing(QQ, names="w,x,y")
    w, x, y = L.fraction_field().gens()
    X = [a + 1/a for a in (w, x, y)]
    V = [a*a - 2 for a in X]
    Z = [x, y, 1/(x*y)]
    s, t = sum(Z), sum(1/a for a in Z)
    A = X[0]

    def mon(v):
        return prod(a**b for a, b in zip((w, x, y), angular(C, i, v)))

    for i in range(1, 5):
        roots = [sum(mon(-vector(v)) for v in pos if v[i-1] == j) for j in (1, 2)]
        height = (2, 6, 6, 2)[i-1]
        layers = [sum(m * mon(v) for v, m in reps[i-1].items()
                      if v[i-1] == height-j) for j in range(5)]
        P, T = roots
        assert layers[:2] == [1, P]
        P2 = P(w*w, x*x, y*y)
        Q = (P**2 + P2)/2 + T
        if i == 1:
            assert P == prod(X) + sum(X) and T == 1
            assert layers[2] == 4 + sum(V) + sum(a*b for a, b in combinations(X, 2))
        if i == 4:
            assert P == prod(X) and T == 1 + sum(V)
            assert layers[2] == 2 + sum(V)
            assert Q == prod(V) + sum(a*b for a, b in combinations(V, 2)) + 3*sum(V) + 5
        if i in (1, 4):
            p = P(w, w, w)
            F = 3 * ((w**2+1)**2) - 7*w**2 if i == 1 else 3*(w**4+1)-2*w**2
            ratios = ((9, 40), (17, 16)) if i == 1 else ((9, 32), (43, 32))
            for J, (num, den) in zip((layers[2], Q), ratios):
                a = J(w, w, w).derivative(w)
                b = p * p.derivative(w)
                assert L(b.numerator()).gcd(L(F)).is_constant()
                assert not L((den*a-num*b).numerator()).quo_rem(L(F))[1]
        if i == 2:
            assert P == A*(s*s-t) and T == t*t-s
            h4 = s**4-3*s*s*t+t*t+2*s
            assert layers[2] == Q - (A*A-1)*h4
        if i == 3:
            assert P == A*s and T == (A*A-1)*t
            assert layers[2] == A*A*t
            # The exceptional smoothing layer. Reduce on w^2+1=0.
            assert not L((layers[4] - (t*t-s)).numerator()).quo_rem(L(w*w+1))[1]
            assert all(layers[j](-w, x, y) == (-1)**j*layers[j] for j in range(5))


def full_width(reps):
    """Univariate tests on C3 and on both middle F4 characters."""
    K = GF(29)
    R = PolynomialRing(K, "T")
    T = R.gen()
    directions(3)
    primitive = Counter(signed_units(3)+list(product((-1, 1), repeat=3)))
    for W, v, bound, z, z0, a in (
        (primitive, (1, 1, 0), 5, (1, 26, 13), (1, 28, 26), 25),
        (reps[1], (1, 0, 0, 0), 12, (1, 18, 8, 13), (1, 9, 4, 16), 23),
        (reps[2], (1, 0, 0, 0), 8, (1, 27, 24, 17), (1, 5, 19, 28), 14)
    ):
        n = len(v)
        hv = {m: sum(a*b for a,b in zip(v, m)) for m in W}
        height = max(hv.values())
        assert min(hv.values()) == -height
        assert n*height == bound or (n == 3 and height == 2
            and sum(abs(a) == 2 for a in hv.values()) == 4)

        def section(u):
            mats = [matrix(K, n) for _ in range(2*height+1)]
            for m, mult in W.items():
                c = prod(K(x)**b for x, b in zip(u, m)) * mult
                mats[hv[m] + height] += matrix(K, n, n, [c*i*j for i in m for j in m])
            f = sum(T**j*M for j, M in enumerate(mats)).det()
            assert f.valuation() >= n*height-bound and f.degree() <= n*height+bound
            return f // T**(n*height-bound)

        G = section(z)
        assert G.degree() == 2*bound and G[0]
        # Frobenius test for irreducibility over F_29.
        assert not ((pow(T, 29**G.degree(), G)-T) % G)
        for prime in ZZ(G.degree()).prime_divisors():
            assert G.gcd(pow(T, 29**(G.degree()//prime), G)-T) == 1
        f = section(z0)
        assert f(a) == 0 and f.derivative()(a)


def inner_smoothing():
    R = PolynomialRing(ZZ, names="x,y,z")
    x, y, z = R.gens()
    s, t, u = x+y+z, x*y+y*z+z*x, x*y*z

    def h(j, vec):
        return sum(prod(L) for L in combinations_with_replacement(vec, j))

    def D(f, a):
        return a*f.derivative(a)-z*f.derivative(z)

    def H(f):
        return matrix([[D(D(f, a), b) for b in (x,y)] for a in (x,y)])

    for k in (1, 2):
        B = h(k, (x,y,z))
        G = vector([D(B, a) for a in (x,y)])
        n = vector([G[1], -G[0]])
        b = H(B).det()
        J = n*H(B)*n
        L = B*b-J
        if k == 1:
            assert b == t and L == 9*u
            Q = -h(2, (x,y,z))
            Qspecial = h(2, (x*y,y*z,z*x))
            checks = [(B,b*J,(5,26,27),26,28),
                      (J,n*H(Q)*n,(3,11,22),4,20),
                      (J,n*H(Qspecial)*n,(3,11,22),28,20)]
        else:
            assert b == 4*t*s*s + 8*t*t-35*u*s
            assert L == 9*u*(s**3+2*s*t+5*u)
            Q = -h(2, (x*x,y*y,z*z)) + h(2, (x*y,y*z,z*x))
            Qspecial = Q + h(4, (x,y,z))
            checks = [(B,b*J,(1,12,17),3,24),
                      (J,n*H(Q)*n,(2,10,16),15,15),
                      (J,n*H(Qspecial)*n,(2,10,16),16,15)]
        for f, g, pt, val, slope in checks:
            assert prod(pt) % 29 == 1
            assert f(*pt) % 29 == 0 and g(*pt) % 29 == val
            assert D(f, y)(*pt) % 29 == slope



def edge_layers(C, pos):
    """Use actual roots before any simplification at x^d=1, x different from 1."""
    R = PolynomialRing(QQ, names="x,u,v,z")
    x, u, v, z = R.fraction_field().gens()

    def S(j):
        return sum(x**i for i in range(j+1))

    def h(j, L):
        return sum(prod(Q) for Q in combinations_with_replacement(L, j))

    for i, j, l, m, k in ((0,1,2,3,2), (3,2,1,0,1)):
        Z = [u,v,1/(u*v)]
        P = h(k,Z)

        def item(beta):
            a = -C * vector(beta)
            return x**beta[i] * u**(a[l]+a[m]) * v**a[m]

        Y, T = [sum(item(b) for b in pos if b[j] == n) for n in (1,2)]
        assert Y == (1+x)*P
        # The shifted term of cost 2 occurs only when k=2.
        ext = (P**2-h(k, [t*t for t in Z]))/2
        N = (k-1)*S(2)*ext
        assert T + (Y(x*x,u*u,v*v,z*z)-Y**2)/2 + N == -x*h(2*k,Z)

    for i, p, q, h0 in ((1,0,2,1), (2,3,1,2)):
        def item(beta):
            a = -C * vector(beta)
            return x**beta[i] * u**beta[p] * v**beta[q] * z**a[3-p]

        Y, T = [sum(item(b) for b in pos if b[p]+b[q] == n) for n in (1,2)]
        P = z + 1/z
        assert Y == (1+x)*u + S(h0)*v*P
        N = u*v*S(1+h0)*P + v*v*S(2*h0)
        assert T + (Y(x*x,u*u,v*v,z*z)-Y**2)/2 + N == (
            -x*(u*u+(h0-1)*S(2)*v*v*(P*P-1))
        )


def short_sign_test():
    """Compute the d=2 B2 face and first transverse term via the B3 exterior cube."""
    R = PolynomialRing(ZZ, names="x,y")
    x, y = R.gens()
    f, ell = R.zero(), R.zero()
    v = signed_units(3)+[(0,0,0)]
    for triple in combinations(v,3):
        a, b, c = [1-sum(col) for col in zip(*triple)]
        term = x**(a+b+c)*y**(a+b)
        if a == 0:
            f += term
        if a == 1:
            ell += term

    def D(g, t):
        return t*g.derivative(t)

    B = matrix([[f, D(f,x), D(f,y)]] +
               [[D(f,t), D(D(f,t),x), D(D(f,t),y)] for t in (x,y)])
    assert B.det()(-1,y) == 8*y*y*(y*y-y+1) and ell(-1,y) == y*y
    # h=2 curvature resonance. The only possible label is odd.
    assert [d for d in range(2,10) if 44 % (5*d-1) == 0] == [9]


def angular_pencil():
    """Log derivative numerator and separation by varying the line direction."""
    K = GF(29)
    T = PolynomialRing(K, "t")
    t = T.gen()
    for k in (1, 2):
        if k == 1:
            x, y, z = t, 3*t-2, T.one()
            P, G, H = x+y+z, x-z, y-z
        else:
            A, B = 2*t**2-2*t-6, 5*(t-3)
            x, y, z = A-B, A-t*B, A
            P = x*x+y*y+z*z+x*y+y*z+z*x
            G, H = 2*x*x+x*y-y*z-2*z*z, 2*y*y+x*y-x*z-2*z*z
            assert matrix(K, [[v[j] for j in range(3)] for v in (x,y,z)]).det()
        assert H == 3*G
        factors = [(P,6), (G,6), (P**2-49*G**2,-3), (x*y*z,-2*k)]
        D = prod(f for f, _ in factors)
        assert D.degree() == 4*k*k+3*k-1 and D.is_squarefree()
        C = sum(n*f.derivative()*(D//f) for f, n in factors)
        assert C.degree() == D.degree()-1 and C.gcd(D) == 1 and C.is_squarefree()
        # Distinct slopes g^2/p^2 separate the critical levels over C(a,c).
        V = T.quotient(C)
        Y = V(G**2)/V(P**2)
        assert Y.matrix().charpoly().is_squarefree()


def main():
    C, pos, reps = characters()
    radial(C, pos, reps)
    edge_layers(C, pos)
    short_sign_test()
    print("Root, radial and edge layers, short sign and end velocities passed.")
    full_width(reps)
    inner_smoothing()
    print("Full-width sections and both internal smoothings passed over F_29.")
    angular_pencil()
    print("Line and conic ramification and distinct critical slopes passed.")


if __name__ == "__main__":
    main()
