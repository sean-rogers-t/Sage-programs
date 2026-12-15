"""Exact controls for F4_JOINT_REVIEW.md, using Python 3 and SymPy.

Sine and stationary equations are tested symbolically for all labels.
A direct orthogonal-coordinate Freudenthal recursion checks actual
full F4 gradient, Hessian, and higher derivatives at the delicate pins.
"""
from collections import Counter
from itertools import product
import sympy as S


def axis():
    x,t,d,z,b,w=S.symbols("x t d z b w")
    for j in (2,3):
        C=int(j==2)
        n=d+3 if C else 2*d+5
        sym=(1 if C else 1-x*x*t*t)/((1-x*t)**(4 if C else 5)*(1-x*x*t)*(1-t))
        # Start from ordinary symmetric powers on the axis, with the harmonic
        # subtraction in B. Apply t d/dt to sum polynomials in d.
        def gf(p):
            out=0
            for c in S.Poly(p,d).all_coeffs():
                out=t*S.diff(out,t)+c/(1-t)
            return out.subs(t,x*t)
        alpha=n*(n*n-1)/(j*(j*j-1))
        beta=n*(n*n-j*j)/(j*j-1)
        num=x**(5+C)/(1-x*x*t)-1/(1-t)-(x**(4+C)-x)*gf(alpha)+(x**(3+C)-x*x)*gf(beta)
        assert S.cancel(num-(x-1)**5*(x+1)**C*sym)==0
        # Independent simultaneous N=N'=0 check.
        c=(n*n-1)/(j*j-1)
        cosh=c*S.chebyshevt(j,b)-(c-1)*b
        sinh=n*(c*S.chebyshevu(j-1,b)/j-(c-1))
        answer=-(n*n-1)*(n*n-j*j)*(b-1)**2*(1 if C else (b+1)**2)
        answer*=((n*n-1)*b*b-n*n+(2*b+2 if C else 4))/(9 if C else 36)
        assert S.expand(cosh*cosh-(b*b-1)*sinh*sinh-1-answer)==0
    # d remains symbolic for the B3 stationary elimination.
    U=w*w*x**5-1-alpha*w*(x**4-x)+beta*w*(x**3-x*x)
    D=lambda f:S.expand(x*f.diff(x)+d*w*f.diff(w))
    V=S.expand((x-1)*D(U)/x-5*U)
    res=S.resultant(V,S.cancel(D(V)/w),w)
    Q=(72*(d-1)**2-4*(d-1)*(11*d-32)*z+4*(5*d*d+2*d+38)*z*z
       -(11*d*d+49*d+78)*z**3+2*(d+2)*(d+3)*z**4)
    R=S.cancel(Q.subs(z,(x-1)*(d-1))/(d-1)**2)
    expect=-d*(d+1)*(d+2)*(d+3)*(d+4)*(2*d+5)**2*x**4*(x-1)**5/36
    assert S.expand(res-expect*R)==0
    for q,sg in [(2,1),(S.Rational(23,10),-1),(S.Rational(18,5),-1),(S.Rational(15,4),1)]:
        assert min(S.Poly(sg*Q.subs({z:q,d:d+3}),d).all_coeffs())>0
    assert S.discriminant(5*(11*d*d+49*d+78)-53*(d+2)*(d+3),d)<0
    for i in [1,2]:
        G=S.cancel(U.subs({w:x**i,d:i})/(x-1)**5)
        assert S.gcd(G.diff(x),G.diff(x,2))==1
    print("Both axis generating functions, simple-root equations, quartic and signs passed")


def cofactors():
    a,b,c=S.symbols("a b c")
    for E,first in [([a,b,c],[1]*3),([S.Rational(j,2) for j in (5,3,1)],[1,-1,1])]:
        def det(shift=0,mid=3):
            return S.Matrix([[s*x**shift,x**mid,x] for x,s in zip(E,first)]).det()
        R=S.cancel(det(2)/det())
        T=S.cancel(det(0,5)/det())
        assert S.cancel(R+T-sum(x*x for x in E))==0
        assert S.cancel(R+(a*b*c/(a+b+c) if E[0]==a else -S.Rational(5,4)))==0
    print("Confluent three-sine Hessian identities passed")


# Doubled orthonormal coordinates, never fundamental-weight deficits.
SIMPLE=((0,2,-2,0),(0,0,2,-2),(0,0,0,2),(1,-1,-1,-1))
FUND=((2,2,0,0),(4,2,2,0),(3,1,1,1),(2,0,0,0))
RHO=(11,5,3,1)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def add(x,y,m=1):
    return tuple(a+m*b for a,b in zip(x,y))


def roots():
    found=set(SIMPLE)
    todo=list(found)
    while todo:
        x=todo.pop()
        for a in SIMPLE:
            z,u=divmod(2*dot(x,a),dot(a,a))
            assert not u
            y=add(x,a,-z)
            if y not in found:
                found.add(y)
                todo.append(y)
    assert len(found)==48
    return [x for x in found if dot(x,RHO)>0]


POS=roots()


def weights(labels,c1=None,c4=None):
    top=tuple(dot(labels,x) for x in zip(*FUND))
    norm=dot(add(top,RHO),add(top,RHO))
    W={top:1}
    layer={top}
    while layer:
        candidates={add(x,a,-1) for x,a in product(layer,SIMPLE)}
        layer=set()
        for x in candidates:
            if c1 is not None and sum(top[:2])-sum(x[:2])>2*c1:
                continue
            if c4 is not None and top[0]-x[0]>c4:
                continue
            den=norm-dot(add(x,RHO),add(x,RHO))
            if den<=0:
                continue
            num=0
            budget=dot(RHO,top)-dot(RHO,x)
            for a in POS:
                u=x
                for j in range(budget//dot(RHO,a)):
                    u=add(u,a)
                    if u in W:
                        num+=2*dot(u,a)*W[u]
            assert num>=0 and num%den==0
            if num:
                assert x not in W
                W[x]=num//den
                layer.add(x)
    return top,W


def coordinates(x,axial):
    a,b,h,k=map(S.Integer,x)
    return (a,b/2,h/2,k/2) if axial else ((a+b)/2,(a-b)/2,(h+k)/2,(h-k)/2)


def ends():
    for axial in (False,True):
        for d in [1,2,3,5]:
            lam=(0,0,0,d) if axial else (d,0,0,0)
            top,W=weights(lam,None if axial else 2,2 if axial else None)
            A=Counter()
            for w,m in W.items():
                L,e,h,k=coordinates(w,axial)
                e=-e  # the letters w and z respectively
                j=2*d-L
                for a,b in [(0,0),(1,0),(2,0),(3,0),(0,2),(1,2)]:
                    A[j,a,b]+=m*S.I**int(e*(2 if axial else 1))*e**a*h**b
            assert A[0,0,0]==1 and A[1,2,0]==0
            if axial:
                assert A[1,1,0]==4*S.I and A[1,3,0]==S.I
                assert A[1,0,2]==0 and A[1,1,2]==S.I
                if d>1:
                    assert A[2,2,0]==-22 and A[2,0,2]==-2
            else:
                assert A[1,1,0]==A[1,3,0]==10*S.I
                assert A[1,0,0]==4 and A[1,0,2]==2 and A[1,1,2]==8*S.I
                assert A[2,1,0]/A[1,1,0]==(S.Rational(4,5) if d==1 else 4)
    top,W=weights((0,0,0,1))
    assert sum(W.values())==26
    axis=Counter()
    for w,m in W.items():
        for j in [0,2]:
            axis[w[0],j]+=m*(S.Integer(w[1])/2)**j
    assert [axis[i,0] for i in range(-2,3)]==[1,8,8,8,1]
    assert [axis[i,2] for i in range(-2,3)]==[0,2,2,2,0]
    print("Full F4 end moments and minimal axis passed")


def corner():
    for labels in product((0,1),repeat=4):
        if sum(labels)==0 or labels in [(1,0,0,0),(0,0,0,1)]:
            continue
        top,W=weights(labels,1,1)
        H,u,v=top[2],labels[1],labels[2]
        for i in (0,1):
            layer=[w for w in W if top[0]-w[0]==i and sum(top[:2])-sum(w[:2])==2*(1-i)]
            assert layer
            first=max(w[2] for w in layer)-H
            both=max(w[2]+w[3] for w in layer)-sum(top[2:])
            if i:
                assert (first,both)==((1,2) if labels[3] else (1 if v else -1,0))
            else:
                assert (first,both)==((2,2) if labels[0] else (0,2 if u else 0))
            if H==0:
                assert sum(W[w]*w[2]**2 for w in layer)==(4 if i else 8)
    print("First face exponents and empty-tail variance passed on each octagonal support")


def pin(labels,axial,n,p,persistent=False):
    top,W=weights(labels,None if axial else p,p if axial else None)
    L=coordinates(top,axial)[0]
    q=S.I if n==2 else (1+S.sqrt(-3))/2
    phase=[S.expand(q**i) for i in range(2*n)]
    moments=Counter()
    for w,m in W.items():
        l,e,h,_=coordinates(w,axial)
        v=m*phase[int(2*e)%(2*n)]
        for a,b in [(j,0) for j in range(6)]+[(j,2) for j in range(4)]:
            moments[L-l,a,b]+=v*e**a*h**b
    def J(i,j,k):
        return S.expand(moments[i,j,k])
    for i in range(p+1 if persistent else p):
        assert all(J(i,j,0)==0 for j in range(4 if persistent else 5))
        if not persistent:
            assert J(i,3,2)==-J(i,5,0)/10
    if persistent:
        assert J(0,4,0)
        return
    assert J(0,5,0) and J(p,0,0)
    B=J(p,0,0)
    if n==2:
        assert axial and J(p,1,0)==0 and J(p,2,0)
        a=S.Rational(labels[2]+1+p,2)
        E=[a+labels[1]+1+labels[0]+1,a+labels[1]+1,a]
        assert J(p,2,0)+10*J(p,0,2)==B*(sum(x*x for x in E)-S.Rational(35,4))
        assert J(p,2,0)==B*(-S.prod(E)/sum(E)-S.Rational(5,4))
    else:
        r=q*q
        D=-2*(r+1)/(r-1)-((r+1)/(2*(r-1)) if axial else (r*r+1)/(r*r-1))
        assert S.simplify(J(p,1,0)-D*B)==0


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    axis()
    cofactors()
    ends()
    corner()
    pin((1,1,1,0),True,2,1)
    pin((1,1,1,2),True,2,3)
    pin((2,2,2,0),True,3,1)
    pin((0,2,2,2),False,3,1)
    pin((0,1,1,1),False,2,1,persistent=True)
    print("Full F4 pin coefficients passed over quadratic number fields")
