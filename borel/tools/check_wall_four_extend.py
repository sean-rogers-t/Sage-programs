"""D5 over each active A4 or D4, followed by end faces."""
from check_wall_four_active import configs
from check_wall_end_finish import alt,determinant,div,finish
from functools import lru_cache
from itertools import product
from sage.all import matrix,ZZ
import sys

TESTS=[(1009,(2,3,7,11,17)),(1013,(5,17,37,71,4)),(1019,(103,59,23,17,9))]
A=matrix(ZZ,[[2,-1,0,0,0],[-1,2,-1,0,0],[0,-1,2,-1,-1],
             [0,0,-1,2,0],[0,0,-1,0,2]]).inverse()


@lru_cache(None)
def invariant(w,p,c):
    t=(2*w[0],2*w[1],2*w[2],w[3]+w[4],w[3]+w[4])
    e=[int(sum(A[i,j]*t[j] for j in range(5))) for i in range(5)]
    h=1
    for j,x in zip(c,e):h=h*pow(j,x,p)%p
    return sum(e),h,sum(a*b for a,b in zip(w,c))%p


def faces(I,K):
    for order in [(0,2,3,1,4),(5,4,3,1,2)]:
        if not set(I)<=set(order):continue
        t=next(i for i,j in enumerate(order) if j not in I)
        v=[1,2,None,2,2][t]
        k=[K[I.index(j)]-1 if j in I else 0 for j in order]
        assert k[v]>=1
        k[v]-=1
        z=[j for j in range(5) for _ in range(k[j])]+[t]*k[v]
        z=[j for j in z if j!=v]
        assert len(z)==sum(K)-5
        yield order,z


@lru_cache(maxsize=500)
def factors(w,p,c,i):
    if i<0:
        f=determinant(w,True,p,c)
    else:
        def v(h):return alt(h,True,p,c)[5,5]
        e=tuple(int(i==j) for j in range(5))
        D=v((0,)*5)
        f=div(v(w)*v(e)-v(tuple(a+b for a,b in zip(w,e)))*D,D*D)
        f=f.shift(-int(f.valuation()))
    assert f[0]
    return [(int(g.degree()),int(g.leading_coefficient()/g[0]),int(g[1]/g[0]),int(n))
            for g,n in f.factor()]


def filter_one(w,p,c,indices,cand):
    want={q:invariant(q,p,c) for q in cand}
    cap=max(a for a,b,h in want.values())
    parts=sorted([v for i in indices for v in factors(w,p,c,i)],reverse=True)
    S={(0,1,0)}
    for d,t,h,n in parts:
        if d>cap:continue
        for _ in range(n):
            S|={(a+d,b*t%p,(z+h)%p) for a,b,z in S if a+d<=cap}
            if len(S)>30000:return cand
    return {q for q in cand if want[q] in S}


def refine(r,I,K,w,cand):
    for order,z in faces(I,K):
        def lift(q):return tuple(q[I.index(j)] if j in I else 0 for j in order)
        d=lift(w)
        for p,c in TESTS:
            for i in set(z):
                if not cand:return set()
                v=z.copy()
                v.remove(i)
                ok=filter_one(d,p,c,[-1]+v,{lift(q) for q in cand})
                cand={q for q in cand if lift(q) in ok}
    return cand
