"""Small heights and plane branches for E6 sign degree estimates."""
from sage.all import GF, PowerSeriesRing, PolynomialRing, matrix
from check_wall_e6_joint import values


def probe(d, a, dim, p, D=12, N=180):
    F=GF(p)
    C=PowerSeriesRing(F,'t',default_prec=N)
    t=C.gen()
    Q=PolynomialRing(F,'x,y')
    x,y=Q.gens()
    coeff,_=values(d)
    assert sum(coeff.values())==dim
    def M(i,j):
        return sum(v*(a-b)**i*(a-c)**j*x**b*y**c for (b,c),v in coeff.items())
    J=M(2,0)*M(0,2)-M(1,1)**2
    U,V=M(1,0),M(0,1)
    assert J(0,0)==0 and J.derivative(y)(0,0)!=0
    T=C(0)
    P=J.derivative(y)
    def ev(poly):
        return sum(C(c)*t**i*T**j for (i,j),c in poly.dict().items()).add_bigoh(N)
    for _ in range(N.bit_length()):
        T-=ev(J)/ev(P)
    assert ev(J)==0 and T[1]==-1
    XX,YY,ZZ=ev(U),ev(V),(t*T)**a
    cols=[XX**i*YY**j*ZZ**(D-i-j) for i in range(D+1) for j in range(D+1-i)]
    assert min(w.precision_absolute() for w in cols)>=N
    rank=matrix(F,[[v[k] for k in range(N)] for v in cols]).rank()
    print(d,a,p,rank,len(cols),flush=True)
    # The adjoint is a negative control for the plane restriction.
    assert rank==len(cols)-int(dim==78)
    return rank==len(cols)

def check_small_arcs():
    import sympy as s
    A,B,C=s.symbols('A B C')
    z=A+B+C
    t=A*B+A*C+B*C
    p=A*B*C
    g=(z**2+6*t)*(t**2+6*z*p)-8*z*t*p-7*p**2
    def D(f,X):
        return s.expand(X*s.diff(f,X)-C*s.diff(f,C))
    Q=2*A**2+A+2
    Qa=s.Poly(Q,A,domain=s.QQ)
    def red(f):
        return s.rem(s.expand(f.subs({B:1,C:0})),Q,A)
    out=[]
    for P in (z**2+6*t,g):
        U,V=D(P,A),D(P,B)
        J=s.expand(D(U,A)*D(V,B)-D(V,A)**2)
        a,b=red(s.diff(J,A)),red(s.diff(J,C))
        assert red(J)==0 and a!=0 and red(U)!=0
        d=red(a*(U*s.diff(V,C)-V*s.diff(U,C))-b*(U*s.diff(V,A)-V*s.diff(U,A)))
        assert d!=0
        assert red(4*t if P!=g else 4*(t**3+p*z**3+11*p*z*t-3*p**2))!=0
        r=s.symbols('r')
        R=s.Poly(s.resultant(r*red(U)-red(V),Q,A),r,domain=s.QQ).monic()
        R1=s.Poly((4*r**2-7*r+4) if P!=g else (34*r**2-67*r+34),r,domain=s.QQ).monic()
        assert R==R1
        maps=[r,1/r,1-r,1/(1-r),r/(r-1),(r-1)/r]
        out.extend([s.cancel(R.as_expr().subs(r,m)).as_numer_denom()[0] for m in maps])
        print('Pole derivative',d,'slope',R.as_expr())
    # Each quadratic already exchanges its roots under r -> 1/r.
    L=s.Poly(s.prod(out),r).sqf_part()
    assert L.degree()==12 and Qa.is_irreducible
    # Restriction of the transverse second derivative recovered
    # independently by weight recursion at determinant-one coordinates.
    m,n=values((1,0,0,0,0,1))
    for vals,want in ((m,g),(n,4*(t**3+p*z**3+11*p*z*t-3*p**2))):
        raw=sum(c*(B/A)**(i-2)*(C/B)**(j-2) for (i,j),c in vals.items())
        assert s.cancel(raw*p**2-want)==0
    print('PASS plane poles and transverse derivatives')


if __name__=='__main__':
    check_small_arcs()
    cases=[((0,1,0,0,0,0),1,78),((0,2,0,0,0,0),2,2430),
           ((0,0,0,1,0,0),2,2925),((3,0,0,0,0,0),2,3003)]
    for d,a,dim in cases:
        for p in (1013,1031):
            probe(d,a,dim,p)
