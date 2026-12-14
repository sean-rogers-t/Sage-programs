"""Nonzero even part in E8_ALL_COMPETITOR_QUARTIC.md. Use sage -python."""

from itertools import combinations
from random import Random

from sage.all import PolynomialRing, gcd, matrix, prod, vector
from check_e8_all_competitor import K, P, harmonics


L = PolynomialRing(K, 'x')
x = L.gen()


def restricted(l):
    """Even part in elementary symmetric variables for four squared letters."""
    S = PolynomialRing(K, 'a,b,c,d')
    out = []
    for f in harmonics(l):
        h = f.parent().gen(5)
        if f.subs({h: 0}):
            assert f.subs({h: -h}) == f
            out.append(S(f.change_ring(K)(*(list(S.gens())+[0, 0]))))
    terms = sorted(set().union(*(set(g.dict()) for g in out)))
    assert matrix(K, len(out), len(terms),
                  lambda i, j: out[i].dict().get(terms[j], 0)).rank() == len(out)
    return out


def even_polys(V):
    S = PolynomialRing(K, 4, 'y')
    y = S.gens()
    t = [sum(prod(c) for c in combinations(y, j)) for j in range(1, 5)]
    return [S(f(*t)) for f in V]


def line_data(H, seed):
    """First and second derivatives of every basis member on a line."""
    y = H[0].parent().gens()
    rng = Random(seed)
    u = [K(rng.randrange(P)) for _ in range(4)]
    v = [K(rng.randrange(P)) for _ in range(4)]
    yline = [a+b*x for a, b in zip(u, v)]
    out = []
    for f in H:
        g = f.gradient()
        partials = list(g)+[w.derivative(t) for w in g for t in y]
        out.append([L(w(*yline)) for w in partials])
    return yline, out


def deriv(y, M, params):
    """The first two polar equations, divided by 2."""
    data = [sum(t*p for t, p in zip(params, W)) for W in zip(*M)]
    g = data[:4]
    Y = [y[i]*g[i]**2 for i in range(4)]
    N = sum(Y)
    A = sum(u**2 for u in Y)
    W = [g[i]*(Y[i]*N-A) for i in range(4)]
    return [W[j]*g[j]+sum(2*W[i]*y[i]*data[4+4*i+j] for i in range(4))
            for j in range(2)]


def homogeneous_res(f, g, a, b):
    """Resultant including any common root at infinity."""
    assert f.degree() <= a and g.degree() <= b
    if f.degree() == a:
        return f.resultant(g)*f.leading_coefficient()**(b-g.degree())
    if g.degree() == b:
        return (-1)**(a*b)*g.resultant(f)*g.leading_coefficient()**(a-f.degree())
    return K.zero()


def line_result(l, H, seed):
    y, M = line_data(H, seed)
    d = 3*l-4

    def at(params):
        f, g = deriv(y, M, params)
        return homogeneous_res(f, g, d, d)

    if len(H) == 1:
        return L(at([K.one()]))
    assert len(H) == 2
    bound = 12*d
    assert bound < P
    out = L.lagrange_polynomial([(K(i), at([K(i), K.one()]))
                                 for i in range(bound+1)])
    assert out[bound] == at([K.one(), K.zero()])
    return out


def lines(l, H):
    Q = [line_result(l, H, i) for i in (10, 11)]
    assert gcd(Q).degree() == 0
    assert max(q.degree() for q in Q) == (len(H)-1)*12*(3*l-4)


def invariant_polar(V):
    """Compute N and A in the elementary generators by reducing powers."""
    S = PolynomialRing(K, 'a,b,c,d,r,s,t')
    a, b, c, d, r, s, t = S.gens()
    E = [1, a, b, c, d]
    M = sum(p*f(a, b, c, d) for p, f in zip((r, s, t), V))
    Z = PolynomialRing(S, 'j')
    j = Z.gen()
    base = j**4-a*j**3+b*j**2-c*j+d
    phi = sum(M.derivative(E[i])*sum((-j)**k*E[i-k-1] for k in range(i))
              for i in range(1, 5))
    y = j*phi**2
    powers = [4, a, a**2-2*b, a**3-3*a*b+3*c]

    def trace(f):
        v = f % base
        return sum(v[i]*powers[i] for i in range(4))

    N = trace(y)
    A = trace(y**2)
    return N, A, [N*A.derivative(w)-2*A*N.derivative(w) for w in E[1:]]


def bivariate_result(U, sample, Y):
    """Interpolate the (10,9)-degree d-resultant on one parameter chart."""
    V = PolynomialRing(K, 'p,q,u')
    r, s, j = V.gens()
    t = 1+5405*r+15822*s
    f, g = [z(*list(map(V, sample))+[j, r, s, t]) for z in (U[1], U[3])]
    df, dg = 10, 9
    n = 6*(df+dg)+1
    B = matrix(K, n, n, lambda i, j: K(i)**j)
    exps = [(u, w) for u in range(7) for w in range(7-u)]
    T = matrix(K, n*n, len(exps))
    for idx, (u, w) in enumerate(exps):
        T.set_column(idx, vector(K, [K(i)**u*K(j)**w
                                     for i in range(n) for j in range(n)]))

    def pre(poly, z):
        M = matrix(K, len(exps), z+1)
        for (u, w, k), value in poly.dict().items():
            M[exps.index((u, w)), k] = value
        return T*M

    F, G = pre(f, df), pre(g, dg)
    vals = [homogeneous_res(L(list(F[i])), L(list(G[i])), df, dg)
            for i in range(n*n)]
    W = B.inverse()
    mat = W*matrix(K, n, n, vals)*W.transpose()
    result = Y(mat.dict())
    assert result.degree() <= n-1
    return result


def sixteen(V):
    H = even_polys(V)
    N, A, U = invariant_polar(V)
    S = N.parent()
    a, b, c, d, r, s, t = S.gens()
    assert N.degree(d) == 3 and A.degree(d) == 7
    assert not N.subs({a: 0, b: 1, c: 0})
    a0 = A.subs({a: 0, b: 1, c: 0})
    assert a0.degree(d) == 7
    w = a0.resultant(a0.derivative(d), d)
    assert w.degree() == 52
    factors = [f for f, _ in w.factor()]
    assert sorted(f.degree() for f in factors) == [1, 1, 1, 1, 2, 10]
    linear = [f for f in factors if f.degree() == 1]
    assert not prod(linear)**4 % a0.coefficient({d: 7})
    assert not prod(linear) % (t-5405*r-15822*s)

    for f in linear:
        v = [f.monomial_coefficient(z) for z in (r, s, t)]
        M = matrix(K, [v]).right_kernel().basis()
        lines(16, [sum(x*y for x, y in zip(row, H)) for row in M])

    Y = PolynomialRing(K, 'p,q')
    p, q = Y.gens()
    residual = prod(f for f in factors if f.degree() > 1)
    f = residual(0, 0, 0, 0, p, q, 1+5405*p+15822*q)
    assert f.degree() == 12
    equations = [bivariate_result(U, v, Y) for v in ((2, 3, 7), (7, 2, 11))]
    assert 1 in Y.ideal([f]+equations)


def main():
    counts = []
    for l in range(12, 40, 2):
        V = restricted(l)
        counts.append(len(V))
        if len(V) == 3:
            assert l == 16
            sixteen(V)
        elif V:
            lines(l, even_polys(V))
    assert counts == [2, 1, 3, 1, 2, 2, 1, 1, 1, 0, 1, 0, 0, 0]
    print('Even parts of the high quartic vertical obstruction verified.')
    print('Degree 16: four projective lines and residual degree twelve excluded.')


if __name__ == '__main__':
    main()
