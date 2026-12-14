"""Exact tests for E6_ALL_TOUCH.md. Python or sage -python."""
from collections import Counter
from itertools import product

import sympy as sp

from check_e6_all_edges import (supports, rev, srt, nodes, nb, conn, branch)


def classify():
    counts=Counter()
    shared=set()
    tensor=set()
    for A in supports:
        for key in sorted({srt(A),rev(A)}):
            S=set(key)
            for i in sorted(S):
                B=branch(S,i)
                if len(B)==1:
                    continue
                E=S-{i}
                R=nodes-B-E
                def attached(c):
                    return E&set.union(*(nb(j) for j in c))
                parts=list(conn(R))
                assert all(attached(c) for c in parts)
                rep=min((key,i),(rev(key),rev(i)))
                if any(len(attached(c))>1 for c in parts):
                    counts['shared']+=1
                    shared.add(rep)
                    assert nb('4')&B and '4' in E
                    assert len(R-{'2'})==1
                    u,=R-{'2'}
                    child,=E-{'4','2'}
                    assert nb(u)=={'4',child} and nb(child)=={u}
                    assert '2' in E|R
                    continue
                if any(sum(j in attached(c) for c in parts)>1 for j in E):
                    counts['two tails']+=1
                    tensor.add(rep)
                    assert E=={'4'} and srt(R) in ('256','123')
                    continue
                counts['letters']+=1
                for c in parts:
                    b,=attached(c)
                    x,=nb(b)&c
                    assert len(nb(x)&c)<=1 and all(len(nb(j)&c)<=2 for j in c)
                # Singles at the last scale have no active children
                # or attached satellite. No two have a common parent.
                assert all(len({l for l in nb(j) if len(nb(l))==1})<2 for j in nodes)
    assert tensor=={("14","1"),("34","3")}
    raw=[('145','5'),('146','1'),('146','6'),
         ('1245','5'),('1246','1'),('1246','6')]
    assert shared=={min((S,i),(rev(S),rev(i))) for S,i in raw}
    assert sum(counts.values())==100
    print("Incident inactive edges",dict(counts))


def derivatives():
    # Dual numbers at v=0 for the GL3 quotient. Evaluate the ratio
    # after division by 1-x**N, avoiding any unknown x''.
    t,n,x=sp.symbols('t n x',real=True)
    dx=(x-1)/n
    C=(t+n)*dx/2-x+t*((1+x)-(x+x*dx)/(1+x))
    u=x+1/x
    assert sp.cancel(2*n*(1+x)*C/x-
        (2*n*t*(u+1)-n*(u+2)+t*(2-u)))==0
    i=sp.I
    # First derivative of a complete polynomial on 1,x,xv at i
    def h(k,w):
        v=(1-w)/(1-i)
        return v,((-k*w+i*v)/(1-i))*(i-1)/n+v-1
    f,Df=h(n+t,i)
    g,Dg=h(n+t+1,-1)
    L=1+i
    DL=i*(1+(i-1)/n)
    deriv=(Dg*f-g*Df)/(L*f*f)-DL*g/(L*L*f)
    assert sp.simplify(deriv+(1+i)*(n+t-1)/(2*n))==0
    assert sp.simplify(-4*(i-1)/n/L**2+2*(1+i)/n)==0
    for a in range(3,52):
        # Alternating log derivatives on the pole hyperplane
        m=lambda k,m:sum((-1)**(k-j)*(2*j-k)**m for j in range(k+1))
        if a%2:
            assert m(a,1)==a+1 and m(a,2)==0
            assert m(a,3)==(a+1)*((a+1)**2-3)
        else:
            assert m(a,2)==a*(a+2)


def tableau_checks():
    # Independent GL branching. Remove two horizontal strips from the
    # (d,0,t-1,0) representation, at prescribed numbers of the last
    # two letters. Compute the three-letter residue by interlacing.
    from functools import lru_cache
    x=sp.Symbol('x')
    y=2
    @lru_cache(None)
    def trim(lam,k):
        return [v for v in product(*(range(b,a+1)
                for a,b in zip(lam,lam[1:]))) if sum(v)+k==sum(lam)]
    @lru_cache(None)
    def tri(lam):
        a,b,c=lam
        return sum((x*y)**(sum(lam)-r-s)*x**(r+s-l)
                   for r in range(b,a+1) for s in range(c,b+1)
                   for l in range(s,r+1))
    def norm(a,b):
        return sp.cancel(tri((a+b,b,0))/x**b)
    cases=0
    for d,t in [(2,3),(3,5),(4,3),(5,4),(6,3)]:
        lam=(d+t-1,t-1,t-1,0,0)
        def coeff(p,q):
            return sp.cancel((x*y)**(p+q)*sum(tri(R)
                for A in trim(lam,q) for R in trim(A,p))/
                (x**(2*t-2)*y**(t-1)))
        F=norm(d,0)
        def check(g):
            assert sp.rem(sp.cancel(g),F,x)==0,(d,t,g)
        assert sp.expand(coeff(0,0)-F)==0
        L=1+y+x*y
        assert sp.expand(coeff(1,0)-F*L)==0
        G=norm(d,t)
        E=y*norm(d+1,t-1)
        check(coeff(t,0)+G)
        check(coeff(t+1,0)+G*L-E)
        check(coeff(t,1)+2*G*L-E-norm(d,t+1))
        cases+=1
    print("Independent two-strip tests",cases)


if __name__=="__main__":
    classify()
    derivatives()
    tableau_checks()
    print("PASS E6 retained-face tests")
