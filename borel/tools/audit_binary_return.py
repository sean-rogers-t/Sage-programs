"""Independent tests of B_TENSOR_BINARY_RETURN. Run with sage -python."""
from itertools import product
from sage.all import QQ, ZZ, matrix, binomial, WeylCharacterRing, prod, PolynomialRing


def columns(x,r):
    s=len(x)-1-r
    return matrix(QQ,[[t**(2*j) for j in range(r)]+
                      [t**(2*j+1) for j in range(s)] for t in x])


def weights():
    count=0
    for n in range(2,6):
        W=WeylCharacterRing("B%d"%n,style="coroots")
        for lab in ([1]+[0]*(n-1),[0]*(n-1)+[2],[1,2 if n==2 else 1]+[0]*(n-2),
                    [0,2]+[0]*(n-2)):
            lam=sum(W.fundamental_weights()[i+1]*e for i,e in enumerate(lab))
            x=[ZZ(2*(lam[i]+n-i)-1) for i in range(n)]
            x=[t if t%4==1 else -t for t in x]
            weights=W(lam).weight_multiplicities()
            for r in range(n):
                if r & (n-1-r):
                    continue
                p={}
                for mu,a in weights.items():
                    j=ZZ(mu[0])
                    p[j]=p.get(j,0)+(-1)**int(sum(mu[i] for i in range(1,r+1)))*a
                assert (not any(v for j,v in p.items() if j))==(columns(x,r).rank()<n-1)
                count+=1
    # The angular leading determinant can vanish while the full matrix has rank.
    x=[-55,-27,41,49,57]
    A=columns(x,1)
    assert A[:4].det()==0 and A.rank()==4
    print(count,"restrictions reconstructed directly, leading cancellation verified")


def coefficients():
    def v(t):
        return QQ(t).valuation(2)
    samples=0
    for m in range(2,21):
        for r in range(1,m):
            s=m-r
            a=matrix(QQ,m+9,m,lambda k,j: int(k==j) if j<r else
                     (8**int(k-j+r)*binomial(QQ(1)/2,k-j+r) if k>=j-r else 0))
            g=a*a[:m].inverse()
            for j,k in product(range(r,m),range(m+1,m+9)):
                b=m-1-j
                d=k-j
                l=binomial(s+k-m,d)*binomial(d-1,b)
                order=2*d-v(prod(range(j+1,k+1)))+v(l)
                assert v(g[k,j])==order
                if not r&s and order<=0:
                    assert any((m+u)%2**min(z+2+int(z).bit_count()
                                              for z in range(u,2*u+4))==0
                               for u in range(1,k-m+1))
                samples+=1
    print(samples,"direct rational coefficient valuations")


def sign():
    # No Euler argument. Eliminate in the two-variable vector inverse
    # on an ordinary rational target. Product of t1 = determinant of multiplication.
    R=PolynomialRing(QQ,names=('t','T','s','S'),order='degrevlex')
    t,T,s,S=R.gens()
    x=t+T
    y=s+S
    for chi,expected in [(x+y,1),((x+2)*(y+2),-1),
                         ((x-2)*(y-2),-1),(x*y,1),((x*x-4)*(y*y-4),1),
                         (x*x+x*y+y*y+x+y-1,1)]:
        f=t*chi.derivative(t)-T*chi.derivative(T)
        g=s*chi.derivative(s)-S*chi.derivative(S)
        for h,k in [(3,7),(5,17)]:
            I=R.ideal([t*T-1,s*S-1,f-h,g-k])
            basis=list(I.normal_basis())
            assert basis
            a=matrix(QQ,[[p.monomial_coefficient(w) for w in basis]
                         for p in (I.reduce(t*u) for u in basis)])
            assert a.det()==expected
    print("Twelve exact vector products agree, including negative signs for reducible inputs")


if __name__=="__main__":
    assert __debug__
    weights()
    coefficients()
    sign()
