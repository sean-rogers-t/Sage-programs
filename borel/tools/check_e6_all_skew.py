"""Exact E6 checks for the Hessian commutator differential. Python + SymPy."""
from functools import lru_cache
from collections import defaultdict
from itertools import product, combinations
from math import prod
from sympy import Matrix, eye

I=range(6)
ed={(0,2),(2,3),(3,4),(4,5),(1,3)}
N=[{k for k in I if (j,k) in ed or (k,j) in ed} for j in I]
C=[[2*int(i==j)-int(j in N[i]) for i in I] for j in I]
G=(3*Matrix(C).inv()).applyfunc(int)
dot=lambda v,w:sum(a*b for a,b in zip(v,w))
dyn=lambda v:tuple(dot(v,w) for w in C)
def getroots():
    seen = {tuple([1]+[0]*5)}
    queue=list(seen)
    for r in queue:
        for k,x in enumerate(dyn(r)):
            w=tuple(t-x*int(j==k) for j,t in enumerate(r))
            if w not in seen:
                seen.add(w)
                queue.append(w)
    return list(sorted(v for v in queue if min(v)>=0))
R=getroots()
assert len(R)==36
s=lambda v:''.join(str(j+1) for j in sorted(v))
pairs=[(r,t) for r in R for t in R if dot(r,dyn(t))==0]
def equiv(S):
    return { (5,1,4,3,2,0)[i] for i in S}
ALL=[set(q) for k in range(1,7) for q in combinations(I,k)]
def opts1(S):
    for i in sorted(S):
        R0=set(I)-S-N[i]
        for r,t in pairs:
            if dyn(r)[i]!=1 or dyn(t)[i]!=1:continue
            if not {j for j in I if r[j]!=t[j]}<=R0:continue
            yield sum(r[j] for j in S),i,r,t
def opts2(S):
    for i in sorted(S):
        for j in sorted(S-N[i]-{i}):
            if (N[i]&N[j])-S:continue
            for r,t in pairs:
                if (dyn(r)[i],dyn(t)[i],dyn(r)[j],dyn(t)[j])!=(1,1,0,1):continue
                if min(t[k]-r[k] for k in S)<0 or t[j]<=r[j]:continue
                u=sum(r[k] for k in S)
                v=sum(t[k]-r[k] for k in S)
                yield min(u,v),u,v,i,j,r,t

def supports():
    counts=[0,0,0]
    special=[]
    for S in ALL:
        U=list(opts1(S))
        if max(U,default=(0,))[0]>=2:
            counts[0]+=1
            continue
        V=list(opts2(S))
        if max(V,default=(0,))[0]>=2:
            counts[1]+=1
            continue
        for k in S:
            labels=[int(j in S)+int(j==k) for j in I]
            assert (any(dot(labels,r)>=2 for _,i,r,t in U)
                    or any(min(dot(labels,r),dot(labels,t)-dot(labels,r))>=2
                           for _,a,b,i,j,r,t in V))
        counts[2]+=1
        special.append(s(S))
    assert sorted(special)==sorted("1 2 3 5 6 16 126".split())
    print("support regimes",counts,special)

@lru_cache(None)
def word():
    a=[1]*6
    steps=[]
    while max(a)>0:
        i=a.index(max(a))
        a=[x-a[i]*v for x,v in zip(a,C[i])]
        steps.append(i)
    assert len(steps)==36
    return steps


@lru_cache(None)
def dem(S):
    p={tuple(int(i+1 in S) for i in I):1}
    for i in word():
        q=defaultdict(int)
        for v,c in p.items():
            l=v[i]
            for j in (range(l+1) if l>=0 else range(l+1,0)):
                u=tuple(b-j*t for b,t in zip(v,C[i]))
                q[u]+=c if l>=0 else -c
        p={x:c for x,c in q.items() if c}
    assert min(p.values())>0
    return p

def test(h,B,p):
    # Dynkin coordinates, metric 3*C^{-1}, scalar factors
    # omitted from gradients and second moments.
    powers={d:0*h for d in (1,4,5,7)}
    A=0*eye(6)
    for v in dem((1,)):
        u=Matrix(v)
        r=int((u.T*G*h)[0])%p
        for d in powers:
            powers[d]+=pow(r,d,p)*u
        A+=pow(r,3,p)*u*u.T
    W=(A*G*B-B*G*A)%p
    assert W+W.T==0*eye(6) or (W+W.T)%p==0*eye(6)
    t=0
    for i,j in combinations(I,2):
        t+=int(W[i,j])*int(Matrix.hstack(*powers.values(),
                                eye(6)[:,i],eye(6)[:,j]).det())
    return t%p

def small():
    for p in (1009, 1013):
        a,b=Matrix(C[0]),Matrix(C[5])
        h=Matrix([0,2,3,5,7,0])
        t=test(h,a*b.T+b*a.T,p)
        print("wall functional",p,t)
        assert t!=0
        for S in [(1,),(2,),(3,),(1,6),(1,2,6)]:
            h=Matrix([0]*6)
            B=0*eye(6)
            for v,c in dem(S).items():
                u=Matrix(v)
                m=int(c*prod(pow(x,n,p) for x,n in zip([2,3,5,7,11,13],v)))%p
                h+=m*u
                B+=m*u*u.T
            value=test(h%p,B%p,p)
            print(S,sum(dem(S).values()),value)
            assert value

if __name__=="__main__":
    supports()
    small()
