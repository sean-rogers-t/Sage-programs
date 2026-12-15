"""Checks for F4_MIXED_SIGN_ALTERNATIVE. Integer arithmetic and SymPy only."""
from collections import Counter
from itertools import permutations
from math import comb
import sympy as S
from check_f4_mixed_upper_freudenthal import freudenthal
from check_f4_mixed_upper_separated import cartan, positive

x,y=S.symbols("x y")


def f(v,u):
    n=v+1
    N=u+1
    return S.cancel((1-x**n-y**N*(1-x**(n+N))+x**n*y**(n+N)*(1-x**N))
                    /((1-x)*(1-y)*(1-x*y)))


def first(v,u,h):
    return S.expand((1+x+x*y+(h-1)*x*x*(1+y+y*y))*f(v,u)-f(v+h,u))


def D(F,t):
    return t*F.diff(t)


def grad(g):
    return S.Matrix([D(g,i) for i in (x,y)])


def hes(g):
    return S.Matrix([[D(D(g,i),j) for j in (x,y)] for i in (x,y)])


def formal():
    for h in [1,2]:
        roots=positive(cartan(2//h))
        # p,i,q,r order, with r-exponent zero.
        R=[[x**j*y**i for i,j,b,c in roots if not c and b==a] for a in (1,2)]
        P=1+x+x*y+(h-1)*x*x*(1+y+y*y)
        assert S.expand(sum(R[0])-P)==0
        assert S.expand(sum(R[1])-(2-h)*x*(1+y+x*y))==0
        layer2=sum(R[1])+sum(a*b for i,a in enumerate(R[0]) for b in R[0][i:])
        ans=0 if h==1 else P.subs({x:x*x,y:y*y})-P**2
        assert S.expand(2*(layer2-P**2)-ans)==0
    # All even v. The two rows of (5) in the face log Hessian rescale independently.
    u,v,d,z=S.symbols("u v d z")
    E=v*(v+2)/4
    F=S.Matrix([[E,-1],[-1,z+4*d]])
    V=S.Matrix([1/E,1])
    Z=1/E-4*d
    assert (F.subs(z,Z)*V).applyfunc(S.cancel)==S.zeros(2,1)
    for h,M,G in [(1,-v*z/2-1,S.Matrix([v/2,-1])),
                  (2,1-z-v*z**2/2,S.Matrix([v*z+1,2-z]))]:
        q=(V.T*G)[0]/M
        if h==1:
            eq=q-(2*u+3*v)/(4*u+8*v)
            assert S.cancel(eq.subs({d:0,u:1,z:1/E})
                            -(5*v*v-10*v-8)/((v+4)*(4+8*v)))==0
            test=(G.T*F.adjugate()*G)[0].subs(z,-2/v)
            assert S.cancel(test-(v**2*(d+S.Rational(1,4))-v))==0
        else:
            assert S.cancel((V.T*G)[0].subs(z,1/E)-2-v/E**2)==0
            assert S.expand(S.discriminant(M,z)-(1+2*v))==0
    print("Grade-two roots and formal curvature equations passed")


def inner_exception():
    g=f(4,1)
    T=first(4,1,1)
    arc=-1-y/2-y**2/4-11*y**3/16
    def jet(p):
        a=S.expand(p.subs(x,arc))
        return sum(y**i*a.coeff(y,i) for i in range(5))
    assert not S.expand(jet(T)).subs(y,0)
    assert all(jet(T).coeff(y,j)==0 for j in range(4))
    L=jet(g)*hes(g).applyfunc(jet)
    R=grad(g).applyfunc(jet)
    B=grad(T).applyfunc(jet)
    Q=(B.T*(L-R*R.T).adjugate()*B)[0].expand()
    assert all(Q.coeff(y,i)==0 for i in range(4))
    assert Q.coeff(y,4)==-S.Rational(101,2)
    print("Exceptional Taylor jet passed")


def end():
    g=f(1,1)
    P=1+x+x*y+x*x*(1+y+y*y)
    K=1+y+x*y
    assert S.expand(first(1,1,1)-x*K*K)==0
    assert S.expand(first(1,1,2)-g*x*K)==0
    point={x:1,y:-S.Rational(1,2)}
    F=hes(S.log(g)).subs(point)
    V=grad(x*K).subs(point)
    assert (V.T*F.inv()*V)[0]==-S.Rational(1,4)
    assert (P.subs({x:x*x,y:y*y})-P**2).subs(point)==-S.Rational(3,2)
    a=S.symbols("a")
    # Coefficient checks cover each threshold and parity in the leading end jet.
    for u in range(1,5):
        for v in range(1,5):
            for h in (1,2):
                T=first(v,u,h).subs(y,-1+a*x).expand()
                if u%2:
                    want=((u+1)//2*a*(a+h-1)-int(v==1)*(u+3)//2*a
                          -int(v==2)+int(v==1 and h==1))
                else:
                    want=a+h-1-int(v==1)
                j=2+u%2
                assert all(not T.coeff(x,i) for i in range(j))
                assert S.expand(T.coeff(x,j)-want)==0
    print("End germs and exceptional rational evaluation passed")


def dual_weights():
    C=cartan(2)
    top=(10,6,24,12)
    # Weyl numerator, followed by geometric-series division, independent
    # of Freudenthal recursion. The x_i cutoff discards only later grades.
    def ok(p):
        return all(i<=b for i,b in zip(p,top))
    D={(0,0,0,0):1}
    todo=list(D)
    while todo:
        a=todo.pop()
        for i,m in enumerate((2,2,1,1)):
            j=int(m-sum(C[i,k]*a[k] for k in range(4)))
            b=a[:i]+(a[i]+j,)+a[i+1:]
            if b not in D:
                D[b]=-D[a]
                todo.append(b)
            assert D[b]==-D[a]
    assert len(D)==1152
    D={p:d for p,d in D.items() if ok(p)}
    for r in sorted(positive(C),key=sum):
        r=tuple(map(int,r))
        # Process increasing total degrees with the newly added weights too.
        V=Counter()
        for p,d in D.items():
            while ok(p):
                V[p]+=d
                p=tuple(i+j for i,j in zip(p,r))
        D={p:d for p,d in V.items() if d}
    _,_,W=freudenthal(2,1,2,6)
    assert D==W and len(W)==493
    return W


def double_layer():
    W=dual_weights()
    # Series in s and delta, with x_p=-(1+delta), x_i=s.
    def mul(f,g):
        r=Counter()
        for (i,j),v in f.items():
            for (k,l),w in g.items():
                if i+j+k+l<=6:
                    r[i+k,j+l]+=v*w
        return r
    A=[[Counter() for _ in range(4)] for _ in range(4)]
    for (b,c,d,e),m in W.items():
        v=(b-5,c-9,d-12,e-6)
        for j in range(min(6-c,b)+1):
            a=m*(-1)**b*S.Integer(2)**(d-2*e)*comb(b,j)
            for p in range(4):
                for q in range(4):
                    A[p][q][c,j]+=a*v[p]*v[q]
    J=Counter()
    for perm in permutations(range(4)):
        sg=(-1)**sum(i>j for r,i in enumerate(perm) for j in perm[r+1:])
        B={(0,0):sg}
        for p,q in enumerate(perm):
            B=mul(B,A[p][q])
        J.update(B)
    coeff=[87415983,58856952,12848976,1013504,25088]
    want={(6-j,j):-S.Rational(27,512)*c for j,c in enumerate(coeff)}
    assert {p:v for p,v in J.items() if v}==want
    Q=sum(c*x**i for i,c in enumerate(coeff))
    P=S.Poly(Q,x,modulus=5)
    assert P==-S.Poly(2*x**4+x**3-x*x-2*x+2,x,modulus=5)
    assert P.gcd(S.Poly(x**25-x,x,modulus=5)).degree()==0
    print("All 493 weights agree independently. Exact Hessian and quartic passed")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    formal()
    inner_exception()
    end()
    double_layer()
