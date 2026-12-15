"""Additional sign tests for the two-active end, F4_MIXED_UPPER §5.

Use Python with SymPy. Complete F4 roots give the inverse denominator.
For the pencil comparisons use weight lists directly, including the
one-variable symmetric-polynomial identities at the two equal letters.
"""
import sympy as S
from collections import Counter
from check_f4_mixed_upper import orbit


def h(j):
    return Counter((a, b, j-a-b) for a in range(j+1) for b in range(j+1-a))


def hook(j):
    return Counter({w:sum(i!=0 for i in w)-1 for w in h(j)
                    if sum(i!=0 for i in w)>1})


def plus(A,B):
    return Counter({w:S.expand(A[w]+B[w]) for w in A.keys() | B.keys()
                   if S.expand(A[w]+B[w])!=0})


def scale(A,c):
    return Counter({w:S.expand(c*v) for w,v in A.items() if c*v!=0})


def multiply(A,B):
    C = Counter()
    for a, v in A.items():
        for b, w in B.items():
            C[tuple(i+j for i,j in zip(a,b))] += v*w
    return C


def centered(A):
    C = Counter()
    for (i,j,l),v in A.items():
        C[(i-l,j-l,0)] += v
    return +C, -C


def roots_and_layers(k):
    m = 2//k
    C = S.ImmutableMatrix([[2,-1,0,0],[-1,2,-m,0],[0,-k,2,-1],[0,0,-1,2]])
    simple, W = orbit(C)
    inv=C.inv()
    roots = set()
    for w in W:
        A=inv*w*C
        for j in range(4):
            if min(A[:,j])>=0:
                roots.add(tuple(A[:,j]))
    assert len(roots)==24
    x=S.symbols("x")
    invden=[h(0)]+[Counter() for _ in range(4)]
    for a,b,c,d in roots:
        if not b:
            continue
        letter=Counter({(k*b-c,c-d,d):x**a})
        for j in range(b,5):
            invden[j]=plus(invden[j],multiply(invden[j-b],letter))
    def evaluate(A):
        return Counter({w:v.subs(x,-1) for w,v in A.items() if v.subs(x,-1)})
    D2=h(2*k) if k==1 else plus(h(4),scale(hook(4),-1))
    assert evaluate(invden[2])==D2
    assert invden[1]==scale(h(k),1+x)
    if k==1:
        assert invden[2]==plus(scale(h(2),1+x+x*x),scale(hook(2),(1+x)**2))
        assert not evaluate(invden[3])
        end4=plus(evaluate(invden[4]),plus(hook(4),scale(multiply(h(2),h(2)),-1)))
        dual=Counter({tuple(-j for j in w):a for w,a in h(2).items()})
        assert centered(end4)==centered(dual)
    # Verify all minimal Levi terms up to N+m if n>m. If n=m=2, N odd
    # the direct calculation only needs through N. For n,N even when k=1
    # the parity check below suffices.
    n,N=S.symbols("n N")
    shifted=S.Matrix([n,N,1,1])
    for w in W:
        if any(min(w[j,:])<0 for j in [0,2,3]):
            continue
        H=w*shifted
        i,j,a,b=map(S.expand,inv*(shifted-H))
        if k==1:
            assert int(j.subs({n:0,N:0}))%2==0
        if not j:
            assert w==S.eye(4)
            continue
        cost=S.expand(j-N)
        assert min(cost.coeff(v) for v in [n,N])>=0
        assert cost.subs({n:2,N:2})>=0
        if not cost.subs({n:2,N:2}):
            assert w==simple[1]
        if cost.subs({n:m+1,N:2})>m:
            continue
        assert w==simple[1] or w==simple[1]*simple[2]
        assert not i and H[0]==n+j
        assert S.expand(H[2]-k*N-1)==0
        assert H[3]==1+int(w==simple[1]*simple[2])
    print("All F4 denominator and numerator checks passed, k =",k)


def pencil():
    rho,q,w=S.symbols("rho q w")
    def entry(D):
        return sum((i-j)**2*q**l*v for (i,j,l),v in D.items()).expand()
    def lon(D):
        return sum((i+j-2*l)**2*q**l*v for (i,j,l),v in D.items()).expand()
    def mu(D,l):
        return S.expand(sum((a+b-2*c)**l*v for (a,b,c),v in D.items()))
    dc=plus(h(4),scale(hook(4),-1))
    assert entry(dc)==32-2*q
    assert lon(dc)==32-2*q-4*q*q+64*q**4
    assert entry(hook(4)).subs(q,-4)==-80
    assert lon(h(2)).subs(q,-S.Rational(1,2))==15
    for i in range(1,7):
        assert S.cancel(5*mu(h(i),3)+(2*i+3)*mu(h(i),2))==0
    for i in [4,6]:
        assert S.cancel(5*i*mu(hook(i),3)+2*(i*i-9)*mu(hook(i),2))==0
    def test(B,C,E,target,exception):
        # M is the coefficient of w^2,w,1 with weights B,−C,rho E.
        m=lambda i:(mu(B,i)*w*w-mu(C,i)*w+rho*mu(E,i)).expand()
        assert S.cancel(m(2)/mu(B,2)-target)==0
        r=S.expand((mu(E,2)*m(3)-mu(E,3)*m(2))/w)
        assert r.coeff(w)!=0 and S.expand(r.subs(w,exception))==0
        return S.expand((entry(C)**2-4*rho*entry(B)*entry(E))/4)
    t1=test(h(1),h(2),scale(h(3),-1),w*w-5*w-15*rho,S.Rational(5,2))
    assert S.factor(S.discriminant(t1,q))==-32*rho*(12*rho+5)
    t2=test(h(2),dc,scale(h(6),-1),w*w-3*w-S.Rational(126,5)*rho,-S.Rational(9,4))
    D2=S.Poly(S.cancel(t2/(4*rho))-(q**3+4*q*q+5*q+10)**2,q)
    assert D2.degree()==2 and S.cancel(D2.LC()-10-1/(4*rho))==0
    E=plus(scale(hook(4),-1),scale(h(4),-rho))
    t3=test(h(2),E,hook(6),w*w+(4+7*rho)*w+21*rho,-11+7*rho)
    p=(1-rho)*(q**3+4*q**2)+(10*rho**2-rho+11)*q/(1-rho)+4-20*rho
    D3=S.Poly(S.cancel(t3-p**2),q)
    assert D3.degree()==2 and S.cancel(D3.LC()+20*rho*(7*rho**2+4*rho+9)/(rho-1)**2)==0
    assert t3.subs(rho,1).expand()==40*q**4+160*q**3+261*q*q+208*q+256
    assert E and entry(E).subs(q,-4).expand()==80+40*rho
    # Direct non-Laurent obstruction in the zero leading-displacement case.
    X,Y,Z=S.symbols("X Y Z")
    U=(Y-Z,Z-X,X-Y)
    def proj(A):
        return sum(c*(X**i*Y**j*Z**l)*(i*U[0]+j*U[1]+l*U[2])**2
                   for (i,j,l),c in A.items()).expand()
    def sym(f):
        A,B,C=S.symmetrize(f,[X,Y,Z],formal=True)
        assert B==0
        e,f,g=[row[0] for row in C]
        return S.factor(A.subs({g:1,f:9/e}))
    assert sym(proj(h(1)))==0
    M=sym(proj(Counter({tuple(2-i for i in w):1 for w in h(2)})))
    (a,)=tuple(M.free_symbols)
    assert S.cancel(M+8*(a**3-27)*(a**3-54)/a**3)==0
    print("All sign-pencil and pole checks passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for k in (1,2):
        roots_and_layers(k)
    pencil()
