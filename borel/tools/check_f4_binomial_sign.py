"""Two-torsion arithmetic for the two F4 binomial character families."""
from collections import Counter
from itertools import combinations, product
from math import gcd
import sympy as s


def roots():
    B=s.Matrix([[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]])
    inverse=B.inv()
    for b in product(range(-2,3),repeat=4):
        q=sum(x*x for x in b)
        if q not in (4,8) or len({x%2 for x in b})!=1:
            continue
        a=s.Matrix([b])*inverse
        if min(a)>=0:
            assert all(x.is_integer for x in a)
            yield tuple(map(int,a)),int(q==4)


def dot(a,b):
    return sum(i*j for i,j in zip(a,b))


def cross(a,b):
    return tuple(a[i]*b[j]-b[i]*a[j] for i,j in [(1,2),(2,0),(0,1)])


def unoriented(a):
    v=tuple(t//gcd(*a) for t in a)
    return max(v,tuple(-x for x in v))


def shadow(rows,i):
    # Compute 1/2 the projected degree modulo 2 by fixed chambers.
    pr=[(r[:i]+r[i+1:],w) for r,w in rows if any(r[:i]+r[i+1:])]
    normals={unoriented(cross(a,b)) for (a,_),(b,_) in combinations(pr,2)
             if any(cross(a,b))}
    total=0
    checks=Counter()
    for nu in normals:
        height2=sum(w*abs(dot(nu,r)) for r,w in pr)
        assert height2%2==0
        if height2%4==0:
            continue
        roots=[r for r,w in pr if not dot(r,nu) and w%2]
        # Characters of the perpendicular lattice mod 2 have two lifts.
        ct=sum(all(dot(v,r)%2==0 for r in roots) for v in product(range(2),repeat=3))
        assert ct%2==0
        checks[ct//2]+=1
        total+=ct//2
        # Independent parity check using intersection subsets of rank 2.
        local=0
        for v in product(range(2),repeat=3):
            J=[a for a in roots if dot(v,a)%2==1]
            t=len({unoriented(a) for a in J})
            local+=max(0,t-1)
        assert (local-ct)%4==0
    return total%2, checks


def escape(rows,i):
    # Coroot directions normal to simple-root walls in the root basis.
    nu=[(2,-1,0,0),(0,-2,2,-1)][i//2]
    h2=sum(w*abs(dot(nu,r)) for r,w in rows)
    assert h2%2==0
    if h2%4==2:
        return 0,Counter()
    keep=next(j for j,t in enumerate(nu) if abs(t)==1)
    h=Counter()
    for v in product(range(2),repeat=4):
        if v[keep]:
            continue
        inc=[r[:keep]+r[keep+1:] for r,w in rows
             if w%2 and not dot(nu,r) and dot(v,r)%2]
        if len(inc)<3 or len(inc)%2:
            continue
        mu=sum((-1)**(k-3) for k in range(3,len(inc)+1) for J in combinations(inc,k)
               if any(dot(cross(a,b),c) for a,b,c in combinations(J,3)))
        if mu:
            h[len(inc),mu]+=1
    return sum(c*u for (b,u),c in h.items())%2,h


if __name__=="__main__":
    R=list(roots())
    assert Counter(t for b,t in R)=={0:12,1:12}
    assert all(sum(row)%2==0 for j in (0,1) for row in zip(*(b for b,t in R if t==j)))
    for L,S in ((2,2),(0,1),(1,1),(2,1)):
        # Weights 0 or 2 distinguish missing and positive even lengths.
        data=[(b,(L,S)[t]) for b,t in R if (L,S)[t]!=0]
        for i in (0,2):
            f,x=shadow(data,i)
            e,y=escape(data,i)
            print((L,S),i+1,"fixed/2",f,"escape/2",e,dict(x),dict(y))
            assert (f+e)%2==S%2
