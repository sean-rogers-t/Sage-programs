"""Exact signed character checks in rank three. Run via sage -python.

Use full weight multiplicities, independent of signed minor expansions.
"""
from sage.all import PolynomialRing, QQ, ZZ, WeylCharacterRing, matrix, vector


R = PolynomialRing(QQ,names="x,y,z")
x,y,z = R.gens()


def S(n,t):
    return sum(t**j for j in range(n+1))


def char(l,a,b,c):
    W = WeylCharacterRing("B3" if l==1 else "C3",style="coroots")
    return W(a,b,c).weight_multiplicities()


def coords(weights,lam,toexp):
    out = {}
    for wt,m in weights.items():
        v = tuple(ZZ(a-b) for a,b in zip(lam,wt.to_vector()))
        e = tuple(map(int,toexp(*v)))
        assert e not in out and min(e)>=0
        out[e] = m
    return R(out)


def J(f,weights):
    # Cauchy matrix in root chart log directions with fractional shift
    V = matrix(R,3,3)
    for e,c in f.dict().items():
        u = vector(QQ,[a-b for a,b in zip(weights,e)])
        V += matrix(R,u.column()*u.row())*R({e:c})
    return V.det()


def two_end(l,a,c,do_factor=False):
    r = QQ(l*c)/2
    p = a+r
    A,B,C = p,p+r,(p+2*r)/l
    W = char(l,a,0,c)
    lam = (p,r,r)
    shift = int(p+r)
    f = coords(W,lam,lambda i,j,k:(shift-j,i+j,(i+j+k)//l))
    assert f(y=0)==x**shift*S(a,x)*S(c,z)
    assert f.derivative(y)(y=0)*x == x**shift*(
        (x+1)*S(a,x)*S(c,z)*S(2//l,z)-S(a+1,x)*S(c+2//l,z))
    h = coords(W,lam,lambda i,j,k:((i+j+k)//l,i+k,i))
    assert h(z=0,y=0)==S(c,x)
    assert h.derivative(z)(z=0,y=0)==S(c,x)
    assert h.derivative(y)(z=0,y=0)==x*(1+x)**(2//l-1)*S(c-1,x)
    j = J(f,(shift-r,B,C))
    # Evaluate common grade two via U,V,s (evaluated at x,y,z below
    # using a fraction field so s^{-1} is defined).
    T = R.fraction_field()
    U,V,s = T.gens()
    D = lambda i:s**i+s**(-i)
    pred = (4*C**2*U**2+4*A**2*V**2*(l**2+(l==2)*D(2))+
            U*V*((l*C+A)**2*D(l+1)+(l*C-A)**2*D(l-1)+(l==2)*A**2*D(1)))
    assert min(map(sum,j.dict()))==2+3*shift
    actual = sum(t*(U*s)**(i-3*shift)*(U/s)**k*(V*s**l)**m
                 for (i,k,m),t in j.dict().items() if i+k+m==2+3*shift)
    assert actual and (actual/pred).numerator().is_constant()
    assert (actual/pred).denominator().is_constant()
    if do_factor:
        factors = [(p,d) for p,d in j.factor() if len(p.dict())>1]
        assert len(factors)==1+3*int(l==1 and c%2==1),factors
        assert all(d==1 for _,d in factors)
    print("Two ends",l,a,c,"factorization" if do_factor else "jets",flush=True)


def first(l,P,Q):
    # Work on the transverse square-root chart y=Y²,z=Z²,w=YZ.
    a,b = P-1,Q-1
    f = coords(char(l,a,b,0),(a+b,b,0),lambda i,j,k:(i,i+j-k,i+j+k))
    assert f(y=0,z=0)==S(a,x)
    U = a+2*b
    j = J(f,(a+b,U,U))
    # First edge linear coefficient after basis determinant change
    W = S(a,x)
    D = lambda p:x*p.derivative(x)
    W = W*D(D(W))-D(W)**2
    assert R({(i,0,0):c for (i,k,m),c in j.dict().items()
              if k==2 and m==0}) == 4*U**2*W*S(a,x)*(1+x)
    # At x=-1 grades are two on x+1 and one each on Y,Z.
    def initial_at_minus(g,expected):
        low = sum(c*(x-1)**i*y**k*z**m
                  for (i,k,m),c in g.dict().items() if k+m<=expected)
        low = R({(i,k,m):c for (i,k,m),c in R(low).dict().items()
                 if 2*i+k+m<=expected})
        assert low and min(2*i+k+m for i,k,m in low.dict())==expected
        return low
    if P%2:
        target = x*(y*y+z*z)+4*(Q!=2)*(y**4+z**4)
        if l==1 and Q==2:
            target -= y*z*(y*y+z*z)
        target -= 4*(y*y-z*z)**2/QQ(P**2-1)
        actual = initial_at_minus(j,4)
    else:
        d = QQ(P)/2
        B = 1 if Q!=2 else -1/d
        M = (l==1 and Q==2)*y*z*(y*y+z*z)
        T = 4*(y**4+z**4)+M
        target = x*x*(y*y+z*z)+x*(B*T-M)
        if Q==3:
            target -= (9*(y**6+z**6)+(y*z)**2*(y*y+z*z)
                       +(l==1)*4*y*z*(y**4+z**4))/d
        if Q==2:
            if l==1:
                target += y*z*T/d
            else:
                assert not j(x=-1)
        actual = initial_at_minus(j,6)
    q,r = actual.quo_rem(R(target))
    assert q and q.is_constant() and not r,(l,P,Q,actual,target)
    print("First edge",l,P,Q,flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for l in (1,2):
        for a,c in [(1,1),(2,1),(2,2),(3,1),(1,3)]:
            two_end(l,a,c,a+c<=3)
        for P,Q in [(2,2),(4,2),(2,3),(2,4),(4,3),(3,2),(3,3)]:
            first(l,P,Q)
