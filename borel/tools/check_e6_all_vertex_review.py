"""Second proof of the E6 first-layer bounds. Requires Sage."""
from itertools import combinations,combinations_with_replacement,product
from math import gcd, prod
from sage.all import CartanType, RootSystem, matrix, vector, QQ, ZZ, PolynomialRing, Polyhedron, GF

C=CartanType(['E',6]).cartan_matrix()
Q=RootSystem(['E',6]).root_lattice()
ROOTS=[tuple(ZZ(r[i]) for i in range(1,7)) for r in Q.positive_roots()]
assert len(ROOTS)==36
P=PolynomialRing(QQ,'x',6)
X=[P(1), *P.gens()]


def coeffs(S):
    m=matrix(P,6,6)
    for b in ROOTS:
        if sum(b[i-1] for i in S)!=1:
            continue
        v=C*vector(ZZ,b)
        mon=prod(x**d for x,d in zip(P.gens(),b))
        for i,j in product(v.nonzero_positions(),repeat=2):
            m[i,j]+=v[i]*v[j]*mon
    ans={}
    for i,j in combinations_with_replacement(S,2):
        ans[i,j]=(-1)**(i+j)*m.delete_rows([i-1]).delete_columns([j-1]).det()
    return {k:v for k,v in ans.items() if v}


def rev(S):
    return tuple(sorted((0,6,2,5,4,3,1)[i] for i in S))


def quotient(S):
    F=coeffs(S)
    # Split off the gcd of all nonzero entries. For a fixed weight,
    # the projective quadratic is evaluated only after that step.
    from functools import reduce
    g=reduce(lambda p,q:p.gcd(q),F.values())
    body=P(0)
    for (i,j),f in F.items():
        a,r=f.quo_rem(g)
        assert not r
        body+=(1 if i==j else 2)*a
    return body,F,g


def vertices(poly):
    # Use exact double description. Recover graph from facets.
    B=Polyhedron(vertices=[tuple(v) for v in poly.exponents()],
                 base_ring=QQ,backend='cdd')
    v=[vector(ZZ,a) for a in B.vertices()]
    assert B.dim()==5
    adj=[set() for _ in v]
    incid=[set(b.index() for b in a.incident()) for a in B.vertices()]
    # Intersection of all common facets has precisely the two ends.
    through=[{j for j,x in enumerate(incid) if k in x}
             for k in range(B.n_Hrepresentation())]
    for j,k in combinations(range(len(v)),2):
        if len(incid[j]&incid[k])<4:
            continue
        common=set.intersection(*(through[i] for i in incid[j]&incid[k]))
        if len(common)==2:
            adj[j].add(k)
            adj[k].add(j)
    return v,adj


def rebuild(v,adj):
    """Set both ends of one primitive edge equal to zero. Determine
    each remaining summand vertex by intersecting lines through known
    neighbors. If no intersection is forced, branch on one short edge.
    """
    edge=[(i,j) for i,A in enumerate(adj) for j in A if j>i]
    i,j=max(((i,j) for i,j in edge if gcd(*(C*(v[i]-v[j])))==1),
            key=lambda e:sum(len(adj[t]) for t in e))
    out=[]
    zero=vector(ZZ,6)
    def search(h):
        if len(h)==len(v):
            if any(h.values()):
                out.append([h[i] for i in range(len(v))])
            return
        pool=[]
        for k in set(range(len(v)))-h.keys():
            known=adj[k]&h.keys()
            if known:
                pool.append((-len(known),
                   min((gcd(*(v[k]-v[l])),l) for l in known),k))
        _,(d,l),k=min(pool)
        def valid(p,j):
            b=v[k]-v[j]
            a=p-h[j]
            pos=next(i for i,c in enumerate(b) if c)
            return 0<=QQ(a[pos])/b[pos]<=1 and a*b[pos]==b*a[pos]
        for t in range(d+1):
            p=h[l]+t*((v[k]-v[l])/d)
            if all(valid(p,j) for j in adj[k]&h.keys()):
                h[k]=vector(ZZ,p)
                search(h)
                del h[k]
    search({i:zero,j:zero})
    return out



# The normalization problem uses ordinary Dynkin labels.
ROWS="12 13 14 15 16 23 24 34 35 123 124 125 126 134 135 136 145 146 235 1235 1236 1245 1246 1346 1356 12346 12356".split()
CHAIN={
    '14':'2 3 3 3','23':'456','24':'31 56','34':'2','35':'42 42',
    '124':'3 3','125':'43','134':'2','135':'42','145':'3','146':'3 5',
    '235':'4 4 4','1235':'4 4','1346':'5','12356':'4'}
SHARED={'23':(2,3,2),'35':(3,5,1),'123':(2,3,2),
        '135':(3,5,1),'1356':(3,5,1)}

def check_gcd(g,key):
    def u(i):
        j={3:1,5:6}.get(i,None)
        return X[i]*(1+X[j] if j and str(j) not in key else 1)
    check=P.one()
    for B in CHAIN.get(key,'').split():
        check*=sum(prod(X[int(i)] for i in B[:l]) for l in range(len(B)+1))
    if key in SHARED:
        i,j,m=SHARED[key]
        check*=(u(i)+u(j))**m
    h,r=g.quo_rem(check)
    assert not r and len(h.dict())==1


def top(F,key):
    j={'12':2,'13':3,'15':5,'16':1,'136':3}[key]-1
    def height(b):
        return 2*b[j]+int(key=='136')*b[0]
    m=max(height(b) for f in F.values() for b in f.exponents())
    faces=[P({b:c for b,c in f.dict().items() if height(b)==m})
           for f in F.values()]
    f=next(f for f in faces if f)
    assert all(a.lc()*f==f.lc()*a for a in faces if a)
    return f,height


def test_line(f,face,w,p,d):
    def h(b):
        return int(sum(i*j for i,j in zip(w,b)))
    l,r=min(map(h,f.exponents())),max(map(h,f.exponents()))
    n=max(map(h,face))-min(map(h,face))
    if n<=0:
        return False
    R=GF(p)
    line=[R(0) for _ in range(r-l+1)]
    for b,c in f.dict().items():
        line[h(b)-l]+=R(c)*prod(R(t)**e for t,e in zip(d,b))
    if not (line[0] and line[-1]):
        return False
    A=PolynomialRing(R,'t')(line)
    sizes={0}
    for a,e in A.factor():
        sizes={i+t*a.degree() for t in range(e+1) for i in sizes}
    if n not in sizes:
        print("  width",n,"missing at",w,p,"degrees",sorted(sizes))
        return True
    return False


def verify(key):
    S=tuple(map(int,key))
    p,F,g=quotient(S)
    check_gcd(g,key)
    vs,a=vertices(p)
    candidates=rebuild(vs,a)
    print(key,len(vs),len(candidates),flush=True)
    assert len(candidates)=={'12':2,'13':1,'15':1,'16':1,'136':1}.get(key,0)
    for h in candidates:
        f,height=top(F,key)
        M=max(map(height,vs))
        face=[u for b,u in zip(vs,h) if height(b)==M]
        j,q = {"12": (3,523), "13": (2,523), "15": (4,503),
               "16": (2,521), "136": (2,503)}[key]
        assert test_line(f,face,matrix.identity(6).row(j-1),q,[2,5,7,13,17,23])


if __name__=='__main__':
    import sys
    assert len({a for s in ROWS for a in (tuple(map(int,s)),rev(tuple(map(int,s))))})==45
    for name in sys.argv[1:] or ROWS:
        verify(name)
    print("PASS E6 graph reconstruction and univariate exclusions")
