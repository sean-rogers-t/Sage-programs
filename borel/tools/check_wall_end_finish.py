"""Independent end facets after the D4 filters, in A and D coordinates."""
from functools import lru_cache
from itertools import permutations,product
import numpy as np
from sage.all import GF, PolynomialRing, matrix, ZZ


@lru_cache(None)
def indices(n,D):
    m=n if D else n+1
    perm=np.array(list(permutations(range(m))),dtype='int64')
    sign=(-1)**sum((perm[:,i]>perm[:,j]).astype('int64') for i in range(m) for j in range(i+1,m))
    flips=np.array([v for v in product((1,-1),repeat=m) if np.prod(v)==1] if D else [(1,)*m],dtype='int64')
    return np.repeat(perm,len(flips),axis=0),np.repeat(sign,len(flips)),np.tile(flips,(len(perm),1))


def deficits(w,D):
    n=len(w)
    perm,sign,flip=indices(n,D)
    if D:
        v=np.array([2*sum(w[i:-2])+sum(w[-2:]) for i in range(n-1)]+[w[-1]-w[-2]],dtype='int64')
        z=v-v[perm]*flip
        a=z.cumsum(axis=1)
        s=a[:,-2].copy()
        a[:,-2],a[:,-1]=(s-z[:,-1])//2,(s+z[:,-1])//2
        assert not (a%2).any()
        a//=2
    else:
        v=np.array([sum(w[i:]) for i in range(n+1)],dtype='int64')
        a=(v-v[perm]).cumsum(axis=1)[:,:-1]
    assert a.min()>=0
    return a,sign


@lru_cache(maxsize=120)
def alt(w,D,p,c):
    T=PolynomialRing(GF(p),'t')
    a,h=deficits(tuple(j+1 for j in w),D)
    deg=a.sum(axis=1)
    for i,x in enumerate(c):
        h=h*np.array([pow(x,j,p) for j in range(int(a[:,i].max())+1)],dtype='int64')[a[:,i]]%p
    b=np.column_stack((a,np.ones(len(a),dtype='int64')))
    def poly(i,j):
        # Integer sums, no floating point.
        z=np.zeros(int(deg.max())+1,dtype='int64')
        np.add.at(z,deg,h*b[:,i]*b[:,j]%p)
        return T(z.tolist())
    return matrix(T,len(w)+1,len(w)+1,poly)


def div(a,b):
    q,r=a.quo_rem(b)
    assert not r
    return q


def determinant(w,D,p,c):
    n=len(w)
    Z=alt((0,)*n,D,p,c)
    V=alt(w,D,p,c)
    f=div(V[n,n],Z[n,n])
    g=[div(V[i,n]-f*Z[i,n],Z[n,n]) for i in range(n)]
    def jet(i,j):
        i,j=min(i,j),max(i,j)
        if i==n:return f
        if j==n:return g[i]
        return div(V[i,j]-f*Z[i,j]-g[i]*Z[j,n]-g[j]*Z[i,n],Z[n,n])
    G=matrix(f.parent(),n+1,n+1,jet).det()
    return G.shift(-int(G.valuation()))


def width(w,D):
    n=len(w)
    # Twice the ordinary height by solving the Cartan equations.
    A=matrix(ZZ,n,n,lambda i,j:2*int(i==j)-int(abs(i-j)==1))
    if D:
        A[n-1,n-2]=A[n-2,n-1]=0
        A[n-1,n-3]=A[n-3,n-1]=-1
    B=A.inverse()
    return int(2*sum(sum(B[i,j]*w[j] for j in range(n)) for i in range(n)))


def finish(r,I,w,cand):
    D=1 in I
    order=list(range(r-1,0,-1)) if D else [0]+list(range(2,r))
    def labels(v):return tuple(v[I.index(j)] if j in I else 0 for j in order)
    for p,c in [(1009,(2,3,7,11,17,19,29)),(1013,(41,17,53,5,8,21,47)),
                (1019,(13,61,19,43,71,97,103)),(1021,(3,13,31,71,11,81,97))]:
        if not cand:break
        G=determinant(labels(w),D,p,c[:r-1])
        bits=1
        for g,m in G.factor():
            for _ in range(m):bits|=bits<<int(g.degree())
        cand={q for q in cand if bits>>width(labels(q),D)&1}
    return cand

