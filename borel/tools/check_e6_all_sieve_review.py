"""Independent E6 width reconstruction, using genuine character layers."""
from collections import defaultdict
from itertools import permutations,product,combinations
from functools import lru_cache
from math import prod
from check_e6_all_edges import supports,srt,nb,nodes,conn

ANG={
'14':'2333','23':'4','24':'35','34':'2','35':'44',
'124':'33','125':'4','134':'2','135':'4','145':'3',
'146':'35','235':'444','1235':'44','1346':'5','12356':'4'}
def adjacent(i,j):
    return int(j in nb(i))
U=(2,2,3,4,3,2)
V=(1,2,2,3,2,1)


@lru_cache(None)
def forest(A,T):
    # Costs by greedy propagation. Return each possible list of
    # omitted path starts except the most expensive one.
    W=nodes-set(T)
    rows=set()
    for seq in permutations(sorted(W)):
        # Put all active sources into the queue, including the retained part.
        cost={j:3**k for k,j in enumerate(seq)}
        reached={j:(0,()) for j in T}
        while W-reached.keys():
            c,j,p=min((cost[j]+d,j,p+(j,)) for j in W-reached.keys()
                      for d,p in ([(0,())] if j in A else
                                   [reached[k] for k in nb(j) if k in reached]))
            reached[j]=c,p
        row=[]
        for _,p in sorted(reached[j] for j in W)[:-1]:
            b=p[0]
            row.append((b in A,srt(nb(b)&set(T))))
        rows.add(tuple(sorted(row)))
    return rows


def caps(A,i,v):
    if i not in A:
        return ANG.get(A,"").count(i)
    return min(sum(v+int(bool(j)) if flag else 1-v for flag,j in row)
               for row in forest(A,i))


def loss(A,i):
    if i not in A:
        return [(0,x) for x in range(caps(A,i,0)+1)]
    return [(w,x) for w in (1,2) for x in range(caps(A,i,w%2)+1)]


def limits(A):
    upper=[max(x-d for d,x in loss(A,i)) for i in '123456']
    choices={}
    for k,i in enumerate('123456'):
        b=min((sum(x*y for x,y in zip(upper,w))-1)//w[k] for w in (U,V))
        pts=set()
        for d0,x in loss(A,i):
            for d in (range(d0,d0+b+1,2) if i in A else (0,)):
                if d-x+upper[k]<=b:
                    pts.add((d,x))
        choices[i]=sorted(pts)
    return choices


from sage.all import ZZ,GF,PolynomialRing,matrix,vector
K=GF(65521)
O=PolynomialRing(K,'x')
const=(K(179),K(307),K(419),K(562))
@lru_cache(None)
def data(T):
    s=len(T)
    c=matrix(ZZ,[[2*(a==b)-adjacent(a,b) for b in T] for a in T])
    # Longest word by walking strictly down from rho. Verify opposition.
    W=matrix.identity(ZZ,s)
    steps=[]
    while any(v>0 for v in W*vector(ZZ,[1]*s)):
        j=next(l for l,v in enumerate(W*vector(ZZ,[1]*s)) if v>0)
        W=W-c.column(j).column()*W.row(j).row()
        steps.append(j)
    assert W**2==1 and all(sum(r)==-1 and min(r)==-1 for r in W.rows())
    return c,steps,(-W).change_ring(ZZ),c.inverse()*(1-W)


@lru_cache(600)
def character(T,d):
    s=len(T)
    c,steps,_,_=data(T)
    N=[[j for j in range(s) if c[i,j]<0] for i in range(s)]
    # Demazure strings in lowering coefficients, signed when the
    # current pairing is negative. No truncation or normalization.
    R={(0,)*s:1}
    for j in steps:
        L=defaultdict(int)
        for b,m in R.items():
            k=d[j]-2*b[j]+sum(b[l] for l in N[j])
            for a in range(min(0,k+1),max(0,k+1)):
                L[b[:j]+(b[j]+a,)+b[j+1:]]+=(m if k>=0 else -m)
        R={b:m for b,m in L.items() if m}
    assert min(R.values())==1 and all(min(b)>=0 for b in R)
    width=tuple(data(T)[3]*vector(ZZ,d))
    assert R[width]==1
    return R


@lru_cache(4000)
def line(T,d,full=False):
    weights=character(T,d)
    N=1+max(sum(u) for u in weights)
    m=(len(T)+1) if full else 1
    a=[[[K.zero()]*N for _ in range(i+1)] for i in range(m)]
    for u,c in weights.items():
        w=K(c)*prod(x**b for x,b in zip(const,u))
        j=sum(u)
        v=(1,)+u
        for t in range(m):
            for r in range(t+1):
                a[t][r][j]+=w*(v[r]*v[t])
    if full:
        R=matrix(O,[[O(a[max(r,t)][min(r,t)]) for t in range(m)] for r in range(m)])
        return R.det()
    return O(a[0][0])


@lru_cache(12000)
def possibilities(T,d,rows):
    # Drop Laurent orders at the origin. Use gcds of entire products.
    s=len(T)
    g=line(T,d,True)
    h=O(0)
    for row in rows:
        term=g
        for active,j in row:
            b=line(T,d)
            if j:
                v=tuple(int(k==j) for k in T)
                b*=line(T,v)
                if not active:
                    b-=line(T,tuple(k+l for k,l in zip(d,v)))
            term*=b
        if term:
            h=h.gcd(term)
    if not h:
        return None
    L={(0,1,0,0)}
    for f,n in sorted(h.factor(),key=lambda pair:-pair[0].degree()):
        if not f[0]:
            continue
        de=int(f.degree())
        hi=int(f[de]/f[0])
        lo=int(f[1]/f[0])
        bk=int(f[de-1]/f[de])
        for _ in range(n):
            L|={(a+de,b*hi%65521,(c+lo)%65521,(e+bk)%65521) for a,b,c,e in L}
            if len(L)>50000:
                return None
    return L


@lru_cache(5000)
def signature(T,l):
    c,_,star,width=data(T)
    h=vector(ZZ,l)
    v=vector(ZZ,width*h)
    return (int(sum(v)),int(prod(x**k for x,k in zip(const,v))),
            int(sum(x*k for x,k in zip(const,h))),
            int(sum(k/x for x,k in zip(const,star*h))))


@lru_cache(200000)
def passes(A,T,d,l):
    if not any(l) or not any(d):
        return True
    opts=possibilities(T,d,tuple(sorted(forest(A,T))))
    return opts is None or signature(T,l) in opts


def test(A):
    opts=limits(A)
    if not all(opts.values()):
        return [0]*7
    cells=[''.join(b) for j in (2,3,4) for b in combinations("123456",j)
           if len(list(conn(b)))==1 and set(A)&set(b)]
    # Visit the junction and its neighbors early, independent of caps.
    order="423516"
    check=[[T for T in cells if order[i] in T and set(T)<=set(order[:i+1])]
           for i in range(6)]
    vals={}
    stats=[0]*7
    directions=[dict(zip("123456",v)) for v in (U,V)]
    def go(k):
        stats[k]+=1
        assert k!=6,(A,vals)
        j=order[k]
        for d,h in opts[j]:
            vals[j]=(d,h)
            if all(sum(r[j]*(h-d) for j,(d,h) in vals.items())+
                   sum(r[j]*max(e-c for c,e in opts[j]) for j in order[k+1:])>0
                   for r in directions) and all(
                       passes(A,T,*map(tuple,zip(*(vals[i] for i in T)))) for T in check[k]):
                go(k+1)
            del vals[j]
    go(0)
    return stats


if __name__=='__main__':
    import sys
    total=[0]*7
    for a in sys.argv[1:] or sorted(map(srt,supports),key=lambda v:(len(v),v)):
        stats=test(a)
        print(a,stats,flush=True)
        total=[x+y for x,y in zip(stats,total)]
    print("PASS",total,line.cache_info(),possibilities.cache_info())
