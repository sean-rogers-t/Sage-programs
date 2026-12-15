"""Keep possible residual labels while growing a connected active tree."""
from check_wall_larger import configs,edge,diagram,costs
from check_wall_larger_faces import sub,inv,refine
from check_wall_four_sieve import ends
import check_wall_larger_faces as faces
from itertools import permutations,product
from functools import lru_cache
import sys


@lru_cache(None)
def windows(r,I,K,m):
    C=diagram('E'+str(r))
    adj=lambda i,j:C[i][j]==-1
    S=I[:m]
    out=[]
    if not 3<=m<=5:return out
    n=m+1
    path={(i,i+1) for i in range(n-1)}
    fork=(path-{(n-2,n-1)})|{(n-3,n-1)}
    for i in S:
        if K[I.index(i)]<2:continue
        z=next(j for j in range(r) if j not in I and adj(i,j))
        for O in permutations(S+(z,)):
            E={(a,b) for a,b in permutations(range(n),2) if a<b and adj(O[a],O[b])}
            if E==fork or E==path:break
        else:continue
        L=[]
        for j,k in zip(I,K):
            if j in S:L+=[O.index(z if j==i else j)]*(k-1-int(j==i))
            else:
                a=[h for h in S if adj(h,j)]
                assert len(a)<=1
                L+=[-3-O.index(a[0]) if a else -2]*k
        assert len(L)==r-n
        out.append((tuple(S.index(j) if j in S else -1 for j in O),E==fork,tuple(L)))
    return out


@lru_cache(maxsize=500000)
def passes(w,D,i,q):
    if not any(q):return True
    if any(x and not y for x,y in zip(q,w)):return False
    for p,c in faces.TESTS:
        c=c[:len(w)]
        v=inv(q,D,p,c)
        if v[0]>300:continue
        S=sub(w,D,i,p,c)
        if S is not None and v not in S:return False
    return True


@lru_cache(maxsize=300000)
def split(w,D,L,q):
    if not any(q):return True
    if not L:return passes(w,D,-1,q)
    i=L[0]
    if i<=-3:
        j=-3-i
        a=q[:j]+(q[j]-1,)+q[j+1:]
        return split(w,D,(-2,)+L[1:],q) or (q[j]>0 and split(w,D,(-2,)+L[1:],a))
    for v in product(*(range(x+1) for x in q)):
        if passes(w,D,i,v) and split(w,D,L[1:],tuple(a-b for a,b in zip(q,v))):return True
    return False


def restrict(r,I,K,w,Q):
    for O,D,L in windows(r,I,K,len(w)):
        def cut(v):return tuple(v[i] if i>=0 else 0 for i in O)
        u=cut(w)
        for i in set(L):
            H=list(L)
            H.remove(i)
            Q={q for q in Q if split(u,D,tuple(H),cut(q))}
            if not Q:return Q
    return Q


def run(index):
    r,S,k,v=configs()[index]
    C=diagram('E'+str(r))
    adj=lambda i,j:C[i][j]==-1
    I=[]
    while len(I)<len(S):
        I.append(max(set(S)-set(I),key=lambda i:(int(any(adj(i,j) for j in I)),k[i]+sum(k[j] for j in I if adj(i,j)),v[i])))
    I=tuple(I)
    K=tuple(k[i] for i in I)
    rows=costs(r,I)
    def bound(i,d):return (r-k[i] if d%2 else k[i])+v[i]-2
    top=tuple(max(bound(i,d)-d for d in (1,2)) for i in I)
    assert max(bound(i,d) for i in I for d in (1,2))<=12
    counts=[0]*len(I)
    tails=[0,0]
    def visit(w,Q):
        m=len(w)
        if m==len(I):
            Q=refine(r,I,k,w,Q)
            if not Q:return
            tails[0]+=1
            print('end',index,I,w,len(Q),flush=True)
            Q=ends(r,I,w,Q)
            if Q:
                tails[1]+=1
                print('remaining',index,I,w,len(Q),sorted(Q)[:5],flush=True)
            return
        i=I[m]
        if m:
            l=next(j for j in range(m) if adj(I[j],i))
            assert sum(adj(j,i) for j in I[:m])==1
            j=I[l]
        rem={q:min((sum(a*b for a,b in zip(row,tuple(x-y for x,y in zip(q,w))+top[m:]))-1)//row[m]
                   for row in rows) for q in Q}
        # bound(i,d) <= top[m]+2, so no larger label can fit.
        for d in range(1,max(rem.values())+3):
            h=bound(i,d)
            allowed={q for q in Q if d+top[m]-h<=rem[q]}
            if not allowed:continue
            if m:
                P=edge(w[l],d,k[j]-1,k[i]-1,v[j]-k[i],v[i]-k[j],r)
            U={q+(t,) for q in allowed for t in range(h+1)
               if d+top[m]-t<=rem[q] and (not m or (q[l],t) in P)}
            if not U:continue
            b=w+(d,)
            U=restrict(r,I,K,b,U)
            if U:
                counts[m]+=1
                visit(b,U)
    visit((),{()})
    print('done',index,counts,tails,flush=True)
    assert not tails[1]


if __name__=='__main__':
    import argparse
    from multiprocessing import get_context
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--second',action='store_true')
    p.add_argument('-j',type=int,default=1)
    p.add_argument('batch',nargs='*',type=int)
    args=p.parse_args()
    assert len(configs())==24
    if args.second:
        # Independent specializations for the larger windows.
        # Low-rank inputs and the last end tests are unchanged.
        faces.TESTS=[(1031,(7,13,29,53,19,3)),(1033,(11,67,31,37,97,5)),
                     (1039,(23,19,43,101,79,61))]
    tasks=args.batch or list(reversed(range(24)))
    if args.j==1:
        for j in tasks:run(j)
    else:
        with get_context('fork').Pool(args.j) as pool:
            pool.map(run,tasks,chunksize=1)
    print("Passed",len(tasks),"larger simple-vertex batches")

