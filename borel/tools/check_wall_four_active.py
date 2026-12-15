"""Active-face divisibility for E simple vertices with four active nodes."""
from functools import lru_cache
from itertools import product
from collections import Counter
from sage.all import PolynomialRing,GF
from check_wall_simple_size import supports,costs,diagram
from check_wall_end_finish import alt,determinant,div
from check_wall_three_active import fails
import sys

TESTS=[(1009,(2,3,7,11)),(1013,(5,17,37,71)),(1019,(11,23,53,79))]


@lru_cache(None)
def inv(q,D,c,p):
    if D:
        # order: outer, center, outer, outer
        s=sum(q)+q[1]
        e=[s+j for j in q]
        e[1]=2*s
    else:
        # A4 opposition reverses
        a,b=q[0]+q[3],q[1]+q[2]
        e=[a+b,a+2*b,a+2*b,a+b]
    h=1
    for j,x in zip(c,e):h=h*pow(j,x,p)%p
    return sum(e),h,sum(a*b for a,b in zip(q,c))%p


@lru_cache(maxsize=2000)
def sub(w,D,i,p,c):
    if i<0:
        f=determinant(w,D,p,c)
    else:
        def value(z):return alt(z,D,p,c)[4,4]
        e=tuple(int(i==j) for j in range(4))
        d=value((0,)*4)
        f=div(value(w)*value(e)-value(tuple(a+b for a,b in zip(w,e)))*d,d*d)
        f=f.shift(-int(f.valuation()))
    assert f[0]
    A={(0,1,0)}
    for g,n in sorted(f.factor(),key=lambda v:-v[0].degree()):
        b=int(g.degree())
        if b>260:continue
        h=int(g[b]/g[0])
        l=int(g[1]/g[0])
        for _ in range(n):
            A|={(a+b,v*h%p,(z+l)%p) for a,v,z in A if a+b<=260}
            if len(A)>6000:return None
    return A


@lru_cache(None)
def box(cap):
    return tuple(product(*(range(j+1) for j in cap)))


@lru_cache(maxsize=10000)
def choices(w,D,i,bound):
    # Multiplicity on each edge of the bordered determinant or layer.
    cap=[]
    for j,l in enumerate(w):
        near=lambda a,b: (1 in (a,b) and a!=b) if D else abs(a-b)==1
        if i==-1:h=3*(l%2)+sum(near(j,k) for k in range(4))
        elif i==j:h=1-l%2
        else:h=l%2+int(near(i,j))
        cap.append(min(h,bound[j]))
    assert inv(tuple(cap),D,(1,)*4,1009)[0]<=260
    cand=box(tuple(cap))
    for p,c in TESTS:
        if len(cand)==1:break
        S=sub(w,D,i,p,c)
        if S is not None:cand=tuple(q for q in cand if inv(q,D,c,p) in S)
    return cand


def check(w,D,K,rows,bound):
    G=choices(w,D,-1,bound)
    def sums(vals):
        q=set(G)
        for i in vals:
            choices_i=choices(w,D,i,bound)
            q={tuple(a+b for a,b in zip(u,v)) for u in q for v in choices_i
               if all(a+b<=c for a,b,c in zip(u,v,bound))}
        return q
    ans=None
    for i,k in enumerate(K):
        if k==1:continue
        q=sums([j for j in range(4) for _ in range(K[j]-1-int(i==j))])
        if ans is not None:q&=ans
        else:q={a for a in q if fails(rows,w,a)}
        if not q:return set()
        ans=q
    return ans


def cases(r,I,K,V):
    rows=costs(r,I)
    for parity in product([1,2],repeat=4):
        cap=tuple((r-k if d==1 else k)+v-2 for d,k,v in zip(parity,K,V))
        rem=[sum(h*(m-q) for h,m,q in zip(row,cap,parity))-1 for row in rows]
        def gen(w,limits):
            if min(limits)<0:return
            j=len(w)
            if j==4:
                yield tuple(w),rows,cap
                return
            for h in range(1+min(z//(2*row[j]) for z,row in zip(limits,rows))):
                yield from gen(w+[parity[j]+2*h],[z-2*h*row[j] for z,row in zip(limits,rows)])
        yield from gen([],rem)


def configs():
    for r in [6,7,8]:
        for I,k,v in supports(r):
            if len(I)!=4:continue
            C=diagram('E'+str(r))
            D=sum(C[3][j]==-1 for j in I)==3
            if D:I=[1,3,2,4]
            if not D:
                i=next(i for i in I if sum(C[i][j]==-1 for j in I)==1)
                t=[i]
                while len(t)<4:t.append(next(j for j in I if C[t[-1]][j]==-1 and j not in t))
                I=t
            assert not D or I[1]==3
            yield r,I,D,tuple(k[j] for j in I),tuple(v[j] for j in I)


def run(index):
    r,I,D,K,V=list(configs())[index]
    n=0
    left=0
    for w,rows,cap in cases(r,I,K,V):
        n+=1
        q=check(w,D,K,rows,cap)
        if q:
            left+=1
            print('keep',r,I,w,sorted(q),flush=True)
    print('done',index,n,left,flush=True)


if __name__=='__main__':
    for j in map(int,sys.argv[1:]):run(j)

