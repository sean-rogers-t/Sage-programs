"""Two active nodes and one inactive neighbor in a simple E chart."""
from check_wall_end_finish import alt,div,determinant
from check_wall_four_active import configs,cases,diagram
from check_wall_three_active import fails
from functools import lru_cache
from itertools import product
import sys

TESTS=[(1009,(2,3,7)),(1013,(5,17,37))]


@lru_cache(None)
def allowed(u,v,p,c):
    def V(w):return alt(w,False,p,c)[3,3]
    d=V((0,0,0))
    f=div(V((0,u,v)),d)
    G=determinant((0,u,v),False,p,c)
    T=[]
    for i in (0,2):
        L=div(V(tuple(int(j==i) for j in range(3))),d)
        h=tuple(a+int(j==i) for j,a in enumerate((0,u,v)))
        q=f*L-div(V(h),d)
        T.append(q.shift(-int(q.valuation())))
    out=[]
    for poly in [G,f]+T:
        S={(0,1,0)}
        for g,n in poly.factor():
            h=int(g.leading_coefficient()/g[0])
            a=int(g[1]/g[0])
            for _ in range(n):
                S|={(m+int(g.degree()),b*h%p,(z+a)%p) for m,b,z in S if m+g.degree()<=84}
                if len(S)>8000:break
            if len(S)>8000:break
        def keep(i,j):
            if len(S)>8000:return True
            # A3, labels 0,i,j.
            e=i+j,i*2+j,i+j
            h=1
            for k,t in zip(c,e):h=h*pow(k,t,p)%p
            return (sum(e),h,(c[1]*i+c[2]*j)%p) in S
        out.append({(i,j) for i,j in product(range(13),repeat=2) if keep(i,j)})
    return out


@lru_cache(None)
def pairs(u,v,h,k,a,b,r):
    # h,k counts of remaining twins at first and second, a,b outside adjacency counts
    sets=[g&t for g,t in zip(*(allowed(u,v,p,c) for p,c in TESTS))]
    G,F,U,V=sets
    def sums(A,B):return {(i+x,j+y) for i,j in A for x,y in B if i+x<=12 and j+y<=12}
    L=sums(F,{(0,0),(1,0)})
    M=sums(F,{(0,0),(0,1)})
    factors=[U]*h+[V]*k+[L]*a+[M]*b+[F]*(r-3-h-k-a-b)
    assert len(factors)==r-3
    ans=None
    for t in range(len(factors)):
        Q=G
        for i,Z in enumerate(factors):
            if i!=t:Q=sums(Q,Z)
        ans=Q if ans is None else Q&ans
    return ans


def prune(r,I,K,V,w,rows,cap):
    C=diagram('E'+str(r))
    assert max(cap)<=12
    ans=list(cap)
    for i,k in enumerate(K):
        if k==1:continue
        for j,h in enumerate(K):
            if C[I[i]][I[j]]!=-1:continue
            Q=pairs(w[i],w[j],k-2,h-1,V[i]-h,V[j]-k,r)
            T=[q for q in Q if q[0]<=ans[i] and q[1]<=ans[j]]
            ans[i]=max(q[0] for q in T)
            ans[j]=max(q[1] for q in T)
            if not fails(rows,w,ans):return None
    return tuple(ans)


if __name__=='__main__':
    for j in map(int,sys.argv[1:]):
        r,I,D,K,V=list(configs())[j]
        n=t=0
        for w,rows,cap in cases(r,I,K,V):
            n+=1
            if prune(r,I,K,V,w,rows,cap):t+=1
        print(j,n,t,flush=True)
