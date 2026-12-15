"""Uniform E7 moments on a root axis. Run with SageMath."""
from itertools import product
from math import factorial, comb
from sage.all import (QQ, ZZ, RootSystem, CartanMatrix, PolynomialRing, matrix,
                      vector, prod)

B = CartanMatrix("E7").inverse()
positive = tuple(tuple(ZZ(i) for i in a.to_vector())
                 for a in RootSystem("E7").root_lattice().positive_roots())
axes = positive + tuple(tuple(-v for v in a) for a in positive)
C = CartanMatrix("E7")
ones = (1,)*7
assert len(positive)==63 and tuple(B.row(0)) in positive


def dot(a,b):
    return sum(u*v for u,v in zip(a,b))


data = []
for a in axes:
    v = C*vector(a)
    orth = [b for b in positive if not dot(b,v)]
    assert len(orth)==30
    data.append((a, (-1)**sum(dot(b,v)<0 for b in positive), orth))


def norm(x):
    return sum(B[i,j]*x[i]*x[j] for i,j in product(range(7),repeat=2))


def sample(x,n):
    terms = [(dot(a,x), s*prod(dot(b,x) for b in orth)) for a,s,orth in data]
    arr = [sum(c*u**(33+2*j) for u,c in terms) for j in range(n+1)]
    return [QQ(v)*factorial(33)*factorial(2*j)/(arr[0]*factorial(33+2*j))
            for j,v in enumerate(arr)]


def basis(j,x):
    q = norm(x)
    out = [q**j]
    for k in range(3,j+1):
        s = sum(dot(a,x)**(2*k) for a in positive)
        out.append(q**(j-k)*s)
        if k==3 and j==6:
            out.append(s*s)
    return out


def radial_rows(j,x):
    """Evaluate the invariant radial Laplacian on the chosen basis."""
    u = B*vector(QQ,x)  # simple-root coefficients
    def mul(a,b):
        v,g,l = a
        w,h,m = b
        return v*w, v*h+w*g, v*m+w*l+2*g*C*h
    def laplace(a):
        v,g,l = a
        return l+2*sum((vector(b)*C*g)/dot(b,x) for b in positive)
    q = (norm(x),2*u,14)
    powers = [(QQ.one(),vector(QQ,[0]*7),QQ.zero())]
    for _ in range(j):
        powers.append(mul(q,powers[-1]))
    out = [laplace(powers[j])]
    for k in range(3,j+1):
        d = 2*k
        p = (sum(dot(a,x)**d for a in positive),
             d*sum(dot(a,x)**(d-1)*vector(a) for a in positive),
             2*d*(d-1)*sum(dot(a,x)**(d-2) for a in positive))
        out.append(laplace(mul(powers[j-k],p)))
        if k==3 and j==6:
            out.append(laplace(mul(p,p)))
    return out


def independent(n):
    # Only the rho denominator and the adjoint module are needed.
    R = PolynomialRing(QQ,"t")
    t = R.gen()
    den = R.one()
    for a in positive:
        h = QQ(a[0])/2
        den = (den*sum((h*t)**(2*j)/factorial(2*j+1)
                       for j in range(n+1))).truncate(2*n+1)
    adj = sum((sum(a[0]**(2*j) for a in axes)+(7 if j==0 else 0))
              *t**(2*j)/(133*factorial(2*j)) for j in range(n+1))
    assert adj[0]==1
    weights = [ones,(2,1,1,1,1,1,1)]
    extra = [(1,2,1,1,1,1,1),(1,1,1,1,1,1,2)]
    coeff = [vector(QQ,[1])]
    for j in range(1,n+1):
        rows = [basis(j,x) for x in weights]
        vals = [p[2*j]*factorial(2*j) for p in (den,den*adj)]
        for x in weights+extra:
            rows.append(radial_rows(j,x))
            vals.append(2*(2*j)*(2*j-1)*dot(coeff[-1],basis(j-1,x)))
        a = matrix(QQ,rows)
        assert a.rank()==a.ncols(), (j,a.rank(),a.ncols())
        coeff.append(a.solve_right(vector(QQ,vals)))
        assert a*coeff[-1]==vector(QQ,vals)
    return coeff


EXPECTED = [(1,1), ("79/27","133/45"), ("3383/243","619115/43056"),
            ("65983/729","14212280117/146390400"),
            ("14537413/19683","49125413197/58556160"),
            ("1273999169/177147","451305784019209/50943859200")]


def moments(n=6):
    second = independent(n)
    tests = [ones]+[tuple(1+int(i==j) for j in range(7)) for i in range(7)]
    vals = [sample(x,n) for x in tests]
    P = PolynomialRing(QQ,names=tuple("y%d"%i for i in range(7)))
    x = tuple(2+y for y in P.gens())
    m = []
    for j in range(n+1):
        a = matrix(QQ,[basis(j,v) for v in tests])
        assert a.rank()==a.ncols()
        coeff = a.solve_right(vector(QQ,[v[j] for v in vals]))
        assert coeff==second[j]
        print("coeff",2*j,coeff,flush=True)
        raw = dot(coeff,basis(j,x))
        m.append(raw-sum(comb(2*j,2*l)*m[l]*vals[0][j-l] for l in range(j)))
        if j:
            d = m[1]**j
            assert len(d.dict())==comb(7+2*j,7) and min(d.coefficients())>0
            a = m[j].dict()
            ratios = [a.get(i,0)/v for i,v in d.dict().items()]
            assert (min(ratios),max(ratios))==tuple(map(QQ,EXPECTED[j-1]))
            print(2*j,min(ratios),max(ratios),float(min(ratios)),float(max(ratios)),flush=True)
    assert m[1]==(2*norm(x)-399)/133
    return m


if __name__=="__main__":
    moments()
