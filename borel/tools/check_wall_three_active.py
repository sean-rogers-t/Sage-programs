"""D4 face exclusions for paired E vertices on three active nodes."""
from sage.all import GF, PolynomialRing, matrix, ZZ
from check_wall_simple_size import supports,costs
from check_wall_end_finish import finish
from itertools import product
from functools import lru_cache
from collections import Counter
import numpy as np


def group():
    C=2*np.eye(4,dtype='int64')
    for i in [0,2,3]:C[1,i]=C[i,1]=-1
    I=np.eye(4,dtype='int64')
    stack=[(I*0,1)]
    found={}
    while stack:
        v,s=stack.pop()
        key=tuple(v.ravel())
        if key in found:
            assert found[key][1]==s
            continue
        found[key]=v,s
        for i in range(4):
            z=v.copy()
            z[i]+=I[i]-C[i]@v
            stack.append((z,-s))
    assert len(found)==192
    return np.array([v for v,s in found.values()]),np.array([s for v,s in found.values()])


W,S=group()


def alt(w,c,T,jet=False):
    p=int(T.characteristic())
    a=W@(np.array(w,dtype='int64')+1)
    deg=a.sum(axis=1)
    h=S
    for i in range(4):
        powers=np.array([pow(c[i],j,p) for j in range(int(a[:,i].max())+1)],dtype='int64')
        h=h*powers[a[:,i]]%p
    def poly(z):
        v=np.zeros(int(max(deg))+1,dtype='int64')
        np.add.at(v,deg,z%p)
        return T(v.tolist())
    if not jet:return poly(h)
    b=np.column_stack((a,np.ones(len(a),dtype='int64')))
    return [[poly(h*b[:,i]*b[:,j]) for j in range(5)] for i in range(5)]


def div(a,b):
    q,r=a.quo_rem(b)
    assert not r
    return q


@lru_cache(None)
def denominators(p,c):
    T=PolynomialRing(GF(p),'t')
    D=alt((0,)*4,c,T,True)
    L=[div(alt(tuple(int(i==j) for j in range(4)),c,T),D[4][4]) for i in range(4)]
    return T,D,L


@lru_cache(maxsize=2000)
def polys(w,p,c):
    T,D,L=denominators(p,c)
    V=alt(w+(0,),c,T,True)
    x=[a*T.gen() for a in c]
    f=div(V[4][4],D[4][4])
    g=[div(V[i][4]-f*D[i][4],D[4][4]) for i in range(4)]
    def jet(i,j):
        if i==j==4:return f
        if i==4 or j==4:return g[min(i,j)]
        return div(V[i][j]-f*D[i][j]-g[i]*D[j][4]-g[j]*D[i][4],D[4][4])
    G=div(matrix(T,5,5,jet).det(),x[0]*x[1]**2*x[2]*x[3])
    out=[G]
    for i in [0,3,2]:
        h=tuple(a+int(i==j) for j,a in enumerate(w+(0,)))
        out.append(div(f*L[i]-div(alt(h,c,T),D[4][4]),x[i]*(x[1] if i==3 else 1)))
    assert all(z[0]==1 for z in out)
    return out


def invariant(w,p,c):
    i,j,k=w
    a=i+j+k
    e=(a+i+j,a*2+2*j,a+k+j,a+j)
    h=1
    for b,x in zip(e,c):h=h*pow(x,b,p)%p
    return sum(e),h,sum(x*z for x,z in zip(w,c))%p


@lru_cache(maxsize=2000)
def subsets(w,p,c,index):
    f=polys(w,p,c)[index]
    ans={(0,1,0)}
    for g,n in sorted(f.factor(),key=lambda t:-t[0].degree()):
        d=int(g.degree())
        h=int(g[d]/g[0])
        l=int(g[1]/g[0])
        vals=ans
        nxt=set(ans)
        for _ in range(n):
            vals={(a+d,b*h%p,(z+l)%p) for a,b,z in vals if a+d<=190}
            nxt.update(vals)
        ans=nxt
        if len(ans)>30000:return None
    return ans


def triples():
    for r in [6,7,8]:
        for I,k,v in supports(r):
            if len(I)!=3:continue
            left,right=[j for j in I if j!=3]
            I=[left,3,right]
            rows=costs(r,I)
            K=tuple(k[j] for j in I)
            V=tuple(v[j] for j in I)
            lim=[max(r-a+b-2,a+b-2) for a,b in zip(K,V)]
            top=sum(a*b for a,b in zip(rows[0],lim))
            for w in product(*(range(1,top//h+1) for h in rows[0])):
                bound=tuple((r-a if d%2 else a)+b-2 for d,a,b in zip(w,K,V))
                if fails(rows,w,bound):yield r,I,K,rows,w,bound


def fails(rows,w,vec):
    return all(sum(a*(b-c) for a,b,c in zip(row,vec,w))>0 for row in rows)


def check(w,K,rows,bound):
    cap=list(product(*(range(h+1) for h in bound)))
    assert max(invariant(q,1009,(2,3,7,11))[0] for q in cap)<=190
    counts=[K[0]-1,K[1]-2,K[2]-1]
    choices=[]
    bases=[(1009,(2,3,7,11)),(1013,(5,17,37,71)),(1019,(11,23,53,79))]
    for i,e in enumerate([1]+counts):
        if not e:
            choices.append({(0,0,0)})
            continue
        cand=set(cap)
        for p,c in bases:
            if len(cand)==1:break
            A=subsets(w,p,c,i)
            if A is not None:cand={q for q in cand if invariant(q,p,c) in A}
        choices.append(cand)
    allsets=[]
    for omit,h in enumerate(counts):
        if not h:continue
        cand=choices[0]
        for j,h in enumerate(counts):
            for _ in range(h-int(j==omit)):
                cand={tuple(a+b for a,b in zip(v,q)) for v in cand for q in choices[j+1]
                      if all(a+b<=z for a,b,z in zip(v,q,bound))}
        allsets.append(cand)
    return {q for q in set.intersection(*allsets) if fails(rows,w,q)}


if __name__=='__main__':
    total,left=Counter(),Counter()
    for r,I,K,rows,w,bound in triples():
        key=r,tuple(I)
        total[key]+=1
        a=check(w,K,rows,bound)
        if a:
            left[key]+=1
            assert not finish(r,I,w,a),(r,I,w,a)
    assert sum(total.values())==4307 and sum(left.values())==14
    print("D4 and end exclusions passed:",dict(total),dict(left))
