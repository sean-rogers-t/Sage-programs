"""Local projections beyond four active labels."""
from check_wall_local import pairs
from check_wall_simple_size import supports,costs,diagram
from check_wall_end_finish import alt,div,determinant
from functools import lru_cache
from itertools import product


@lru_cache(None)
def ordinary(u,v):
    best=[set(product(range(13),repeat=2)) for _ in range(4)]
    for p,c in [(1009,(2,3)),(1013,(7,19))]:
        def a(w):return alt(w,False,p,c)[2,2]
        d=a((0,0))
        f=div(a((u,v)),d)
        pol=[determinant((u,v),False,p,c),f]
        for i in [0,1]:
            h=f*div(a((1-i,i)),d)-div(a((u+1-i,v+i)),d)
            pol.append(h.shift(-int(h.valuation())))
        for k,h in enumerate(pol):
            A={(0,1,0)}
            for g,n in h.factor():
                b=int(g.leading_coefficient()/g[0])
                z=int(g[1]/g[0])
                for _ in range(n):
                    A|={(x+int(g.degree()),y*b%p,(w+z)%p) for x,y,w in A if x+g.degree()<=48}
                    if len(A)>3000:break
                if len(A)>3000:break
            if len(A)<=3000:
                best[k]={q for q in best[k] if (2*sum(q),pow(c[0]*c[1],sum(q),p),
                           (c[0]*q[0]+c[1]*q[1])%p) in A}
    return best


@lru_cache(None)
def edge(u,v,h,k,a,b,r):
    G,F,U,V=ordinary(u,v)
    def sums(X,Y):return {(i+x,j+y) for i,j in X for x,y in Y if i+x<=12 and j+y<=12}
    factors=[U]*h+[V]*k+[sums(F,{(0,0),(1,0)})]*a+[sums(F,{(0,0),(0,1)})]*b+[F]*(r-2-h-k-a-b)
    assert len(factors)==r-2
    ans=None
    for t in range(len(factors)):
        Q=G
        for i,Z in enumerate(factors):
            if i!=t:Q=sums(Q,Z)
        ans=Q if ans is None else Q&ans
    for rev in [False,True]:
        if h:
            ans &= pairs(u,v,h-1,k,a,b,r)
        u,v,h,k,a,b=v,u,k,h,b,a
        ans={(j,i) for i,j in ans}
    return ans


def configs():
    return [(r,I,k,v) for r in [6,7,8] for I,k,v in supports(r) if len(I)>=5]
