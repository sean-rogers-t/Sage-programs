"""Larger simple E vertices, overlapping active faces."""
from check_wall_larger import diagram
from check_wall_end_finish import alt,div,determinant
from itertools import permutations,combinations,product
from functools import lru_cache
from sage.all import ZZ,matrix
TESTS=[(1009,(2,3,7,11,17,19)),(1013,(5,17,37,71,13,23))]


@lru_cache(None)
def height(n,D):
    C=matrix(ZZ,n,n,lambda i,j:2*int(i==j)-int(abs(i-j)==1))
    if D:
        C[n-1,n-2]=C[n-2,n-1]=0
        C[n-1,n-3]=C[n-3,n-1]=-1
    B=C.inverse()
    opp=(list(range(n-2))+([n-1,n-2] if n%2 else [n-2,n-1])) if D else list(reversed(range(n)))
    return [[int(B[i,j]+B[i,opp[j]]) for j in range(n)] for i in range(n)]


@lru_cache(None)
def inv(q,D,p,c):
    e=[sum(x*y for x,y in zip(row,q)) for row in height(len(q),D)]
    h=1
    for j,x in zip(c,e):h=h*pow(j,x,p)%p
    return sum(e),h,sum(a*b for a,b in zip(q,c))%p


@lru_cache(maxsize=4000)
def sub(w,D,i,p,c):
    n=len(w)
    if i==-1:f=determinant(w,D,p,c)
    else:
        def a(z):return alt(z,D,p,c)[n,n]
        d=a((0,)*n)
        f=div(a(w),d)
        if i!=-2:
            h=tuple(int(j==i) for j in range(n))
            f=f*div(a(h),d)-div(a(tuple(z+b for z,b in zip(w,h))),d)
            f=f.shift(-int(f.valuation()))
    assert f[0]
    S={(0,1,0)}
    for g,m in sorted(f.factor(),key=lambda v:-v[0].degree()):
        h=int(g.leading_coefficient()/g[0])
        l=int(g[1]/g[0])
        for _ in range(m):
            S|={(a+int(g.degree()),b*h%p,(z+l)%p) for a,b,z in S if a+g.degree()<=300}
            if len(S)>8000:return None
    return S


def valid(w,D,i,cap):
    ans=set(product(*(range(h+1) for h in cap)))
    for p,c in TESTS:
        if len(ans)==1:break
        c=c[:len(w)]
        S=sub(w,D,i,p,c)
        if S is not None:ans={q for q in ans if inv(q,D,p,c)[0]>300 or inv(q,D,p,c) in S}
    return ans


def plus(X,Y,cap):
    return {tuple(a+b for a,b in zip(u,v)) for u in X for v in Y if all(a+b<=c for a,b,c in zip(u,v,cap))}


def filter_face(w,D,layers,Q):
    cap=tuple(map(max,zip(*Q)))
    G=valid(w,D,-1,cap)
    def one(i):
        if i>=-2:return valid(w,D,i,cap)
        k=-i-3
        return plus(valid(w,D,-2,cap),{(0,)*len(w),tuple(int(j==k) for j in range(len(w)))},cap)
    for i in set(layers):
        L=list(layers)
        L.remove(i)
        A=G
        for j in L:A=plus(A,one(j),cap)
        Q=Q&A
        if not Q:break
    return Q


@lru_cache(None)
def charts(r,I,K):
    C=diagram('E'+str(r))
    adj=lambda i,j:C[i][j]==-1
    out=[]
    # Retain three active vertices and the first inactive at one.
    for S in combinations(I,3):
        for i in S:
            if K[I.index(i)]<2:continue
            z=next(j for j in range(r) if j not in I and adj(i,j))
            for O in permutations(S+(z,)):
                edges={(a,b) for a,b in combinations(range(4),2) if adj(O[a],O[b])}
                D=edges=={(0,1),(1,2),(1,3)}
                if D or edges=={(0,1),(1,2),(2,3)}:break
            else:continue
            layers=[]
            for j,k in zip(I,K):
                if j in S:
                    layers+=[O.index(z if j==i else j)]*(k-1-int(j==i))
                else:
                    L=[a for a in S if adj(a,j)]
                    assert len(L)<=1
                    layers+=[-3-O.index(L[0]) if L else -2]*k
            assert len(layers)==r-4
            out.append((O,D,tuple(layers)))
    return out


def refine(r,I,k,w,Q):
    for O,D,layers in charts(r,tuple(I),tuple(k[i] for i in I)):
        def cut(q):return tuple(q[I.index(i)] if i in I else 0 for i in O)
        keep=filter_face(cut(w),D,layers,{cut(q) for q in Q})
        Q={q for q in Q if cut(q) in keep}
        if not Q:break
    return Q
