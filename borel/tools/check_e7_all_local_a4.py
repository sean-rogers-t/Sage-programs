"""SageMath. Two-site confluence for E7_ALL_LOCAL.md, section 15."""
from sage.all import QQ, PolynomialRing, matrix, vector, prod
from itertools import combinations
R = PolynomialRing(QQ, names=('u','p','q'))
u,p,q = R.gens()
T = PolynomialRing(R, names=('v','w'))
v,w = T.gens()

def vand(E):
    return prod(b-a for a,b in combinations(E,2))

def var(E):
    r = len(E)
    return 12*(r*sum(a*a for a in E)-sum(E)**2) - r**2*(r**2-1)

def polys(h,case):
    if case == 1:
        E = [R(0),p,q,q+1,q+2]
        U = [T(1),v,w,u*w,u*u*w]
        mon = [1,v,w] if h==4 else [v,w,v*w,w*w]
    else:
        E = [R(0),p,p+1,q,q+1]
        U = [T(1),v,u*v,w,u*w]
        mon = [1,v,w] if h==4 else [v,w,v*w,w*w,v*v]

    def d(E,U):
        z = [T(0) for _ in range(5)]
        for J in combinations(range(5),5-h):
            I = [i for i in range(5) if i not in J]
            A,B=[E[i] for i in I],[E[i] for i in J]
            c = (-1)**sum(J)*vand(A)*vand(B)*prod(U[i] for i in J)
            for i,cf in enumerate([1,sum(B),sum(B)**2,var(A),var(B)]):
                z[i]+=c*cf
        return z
    D,D1,D2,S1,S2 = d(E,U)
    L,L1,*_ = d(E[:-1]+[E[-1]+1],U[:-1]+[U[-1]*u])
    g=5-h
    rows=[(h+g*u)*D-L,(h+g*u)*D1+g*u*D-L1,
          (u-1)**2*S1+12*u*g*h*(h*h-1)*D]
    if h==3:
        rows.append((u-1)**2*S2+12*u*h*g*(g*g-1)*D)

    def lin(x):
        return vector(R,[x.monomial_coefficient(T(m)) for m in mon])
    M = matrix(R,[lin(x) for x in rows])
    res=[]
    if M.is_square():
        res.append(M.det())
        M=M[:-1,:]
    J=vector(R,[(-1)**i*M.matrix_from_columns([j for j in range(len(mon)) if j!=i]).det() for i in range(len(mon))])
    X,Y,Z=[lin(t)*J for t in (D,D1,D2)]
    H=(u-1)**2*(X*Z-Y**2)+h*g*u*X**2
    if h==4:
        res.append(H)
    else:
        res.append(J[0]*J[3]-J[1]*J[2])
        if case==2:
            res.append(J[1]*J[4]-J[0]*J[2])
            res.append(J[3]*J[4]-J[2]**2)
            res.append(H)
    return res


def check(h, case):
    # Lower bound for q-p. Use a simultaneous substitution via a ring map.
    gap = 1 + case
    translate = R.hom([u, p + 2, p + q + 2 + gap], R)

    def nonzero(f):
        return (f.constant_coefficient() != 0 and
                all(c * f.constant_coefficient() > 0 for c in f.coefficients()))

    reduced = []
    for x in polys(h, case):
        core = R.one()
        for f, exponent in x.factor():
            if f in (u, u-1, 1-u):
                continue
            if f.degree(u) == 0:
                assert nonzero(translate(f))
            else:
                core *= f**exponent
        reduced.append(core)
    degrees = [f.degree(u) for f in reduced]
    assert degrees == {(4,1): [3,3], (4,2): [3,3],
                       (3,1): [3,5], (3,2): [7,7,8,3]}[h,case]

    end = reduced[-1]
    exceptional = []
    for x in reduced[:-1]:
        G = end.resultant(x, u)
        assert G != 0
        sizes = []
        for f, exponent in G.factor():
            sizes.append((f.total_degree(), exponent))
            g = translate(f)
            if nonzero(g):
                continue
            if h == 3:
                assert case == 2
                exceptional.append(f)
                continue
            assert nonzero(g(q=q+10))
            for j in range(10):
                L = g(q=j)
                assert L != 0
                roots = L.univariate_polynomial().roots()
                assert not any(r >= 0 and r.denominator() == 1 for r, e in roots)
        print(h, case, degrees, sorted(sizes), flush=True)
    if exceptional:
        # The three bivariate resultants may have isolated common zeros.
        # Project the remaining factors to the p-axis before taking a gcd.
        assert [f.total_degree() for f in exceptional] == [28, 27, 38]
        A, B, C = exceptional
        X = A.resultant(B, q)
        Y = A.resultant(C, q)
        Z = X.gcd(Y)
        assert (X.degree(p), Y.degree(p), Z.degree(p)) == (511, 765, 159)
        roots = Z.univariate_polynomial().roots()
        assert sorted(roots) == [(-2, 40), (1, 37)]
        print('Rational p-roots', roots, flush=True)


def four_site_norm():
    from sage.all import CyclotomicField
    K = CyclotomicField(24)
    S = PolynomialRing(K, names=('l',))
    Q = S.gen()
    z = K.gen()**8
    v = (-1 + K.gen()**3 + K.gen()**9)/3
    w = v.conjugate()
    assert z**2 + z + 1 == 0 and 3*v*v + 2*v + 1 == 0
    for r in range(3):
        expected = [2*Q**2+8*Q/3+1, 2*Q**2-16*Q/3+K(19)/3,
                    2*Q**2-40*Q/3+K(83)/3][r]

        def pair(x):
            return [v/(4*(v-x)*(v-1)), w/(4*(w-x)*(w-1)),
                    -Q/(2*(1-x))+(x**(-r)-1)/(x-1)]

        a, b = pair(z), pair(z**2)
        V = 1+(a[1]*b[2]-a[2]*b[1])/(a[0]*b[1]-a[1]*b[0])
        assert V*V.map_coefficients(lambda c: c.conjugate()) == expected
        x, y = z, z**2
        A = (x+v+1-K(1)/3)/((x-y)*(x-1))
        B = (y+v+1-K(1)/3)/((y-x)*(y-1))
        wt = 1/(3*(v-1)**2)
        wd = -1/(3*(v-1))
        V = 1+(Q*wd-A*(x**(-r)-1)-B*(y**(-r)-1))/wt
        assert V*V.map_coefficients(lambda c: c.conjugate()) == expected
    print("Four-site exceptional norms verified")


if __name__ == '__main__':
    four_site_norm()
    for h in (4,3):
        for case in (1,2):
            check(h,case)
