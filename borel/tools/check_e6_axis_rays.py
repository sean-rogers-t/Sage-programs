"""Sufficient E6 parity test and an infinite-family extension. Run with sage -python."""
import sys
from sage.all import QQ, ZZ, GF, CartanMatrix, RootSystem, vector, prod, LaurentPolynomialRing

C=CartanMatrix('E6')
B=C.inverse()
axis=3*B.row(0)
roots=[vector(ZZ,r.to_vector()) for r in RootSystem('E6').root_lattice().positive_roots()]
rho=vector(ZZ,[1]*6)
den=prod(r*rho for r in roots if r[0]==0)
R=LaurentPolynomialRing(QQ,'z')
z=R.gen()


def cosets():
    seen={tuple(axis)}
    todo=[axis]
    data=[]
    while todo:
        u=todo.pop()
        a=C*u
        sign=(-1)**sum(b*a<0 for b in roots)
        rr=[b for b in roots if not b*a]
        assert len(rr)==20
        data.append((u,sign,rr))
        for i,v in enumerate(a):
            w=vector(ZZ,list(u))
            w[i]-=v
            if tuple(w) not in seen:
                seen.add(tuple(w))
                todo.append(w)
    assert len(data)==27
    return data


W=cosets()


def terms(x):
    return [(int(u*x),QQ(s*prod(r*x for r in rr))/den,u) for u,s,rr in W]


def jet(x):
    h=x*B*x
    return (sum(c*z**i for i,c,u in terms(x)),
            sum(c*(h-QQ(i*i)/12)*z**i/45 for i,c,u in terms(x)))


def div(a,b):
    h,r=a.quo_rem(b)
    assert not r
    return h


def D(a):
    return z*a.derivative()


def polynomial(f):
    return f.parent().polynomial_ring()(f*f.parent().gen()**(-f.valuation()))


def test(labels, rays, verbose=True):
    x=rho+vector(ZZ,labels)
    b,b2=jet(rho)
    n,n2=jet(x)
    p=div(n,b)
    t=div(n2-p*b2,b)
    assert p(1)==prod(QQ(r*x)/(r*rho) for r in roots)
    assert D(D(p))(1)==12*t(1)
    f=D(p)
    g=D(f)
    k=3 if not (axis*(x-rho))%3 else 1  # redundant parametrization
    for prime in [1009,1013,1019,1021,1031,1033,1039,1049,1061,1063,1069,1087,1091,1093,1097,1103]:
        K=GF(prime)
        F,G,T=(a.change_ring(K) for a in (f,g,t))
        if G.degree()!=g.degree() or G.valuation()!=g.valuation():
            continue
        P=polynomial(G)
        for a,m in P.roots():
            if m!=1 or a**3==1 or not T(a) or not F(a):
                continue
            H=polynomial(F-F(a))
            if H.gcd(P).degree()!=k:
                continue
            if verbose:
                print("labels, quotient redundancy, prime, argument, component, transverse",
                      tuple(labels),k,prime,int(a),int(F(a)),int(T(a)),flush=True)
            # All extra pole checks use p>18. All 27 leading coefficients
            # and denominators are read in characteristic p.
            for ray in rays:
                ray=vector(ZZ,ray)
                assert min(ray)>=0 and max(ray)>0
                prove_ray(x,ray,b,prime,F(a))
            return True
    return False


def prove_ray(x,ray,b,prime,value):
    """Show finiteness on (z,w) with z^3 != 1, by two univariate rank tests."""
    K=GF(prime)
    L=LaurentPolynomialRing(K,2,names=('s','w'))
    s,w=L.gens()
    N=sum(K(c)*s**i*w**int(u*ray) for i,c,u in terms(x))
    B0=sum(K(c)*s**int(i) for i,c in b.dict().items())
    # Clear the denominator of F-c. On its zero set the second equation
    # is just the partial logarithmic derivative in s.
    H=s*(N.derivative(s)*B0-N*B0.derivative(s))-value*B0**2
    J=s*H.derivative(s)
    def plain(a):
        data=a.dict()
        i,j=(min(e) for e in zip(*data))
        p=L.polynomial_ring()({(k-i,l-j):v for (k,l),v in data.items()})
        # Sage Laurent numerator may keep monomial factors. Remove them
        # and all z^3=1 components, which have separate jet checks.
        u,v=p.parent().gens()
        for d in (u,v,u**3-1,u-1,u**2+u+1):
            while not p%d:
                p=p//d
        return p
    p,q=plain(H),plain(J)
    A=p.parent()
    u,v=A.gens()
    checks=[]
    for X,Y in ((u,v),(v,u)):
        for c in range(2,100):
            f,g=(a.subs({Y:K(c)}).univariate_polynomial() for a in (p,q))
            if (f.degree()==p.degree(X) and g.degree()==q.degree(X)
                and f.gcd(g).degree()==0):
                checks.append(c)
                break
        else:
            raise ValueError("no finiteness certificate")
    D0=p.total_degree()*q.total_degree()
    print("ray, specializations, Bezout bound",tuple(ray),checks,D0,flush=True)


if __name__=="__main__":
    if len(sys.argv)>1:
        labels=tuple(map(int,sys.argv[1:]))
        if len(labels)!=6 or min(labels)<1:
            raise ValueError("six strictly positive E6 labels required")
        if not test(labels,[]):
            raise ValueError("inconclusive")
    else:
        rays=[[int(i==j) for i in range(6)] for j in range(6)]+[[1,2,3,4,5,6]]
        for labels in [(2,1,2,1,2,3),(1,2,3,4,5,6)]:
            assert test(labels,rays)
