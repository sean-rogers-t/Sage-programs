"""Independent sign-enumeration replay. Run sage -python tools/audit_e6_facet_gluing.py."""
from itertools import product, combinations
from sage.all import GF, PolynomialRing, prod, matrix, vector, QQ, diagonal_matrix

p = 1009
F = GF(p)
K = GF(p**2, 'j')
R = PolynomialRing(F, 'X')
X = R.gen()
sample = [17,34,134,21,98]


def sqrt_pair(c):
    r = c.sqrt()
    return (r,-r)


def norm(aa, z, rhs):
    # Directly multiply all values over the quadratic splitting field,
    # retaining both entries in each slot even at a repeated root.
    roots = [[(K(a)+s)/2 for s in sqrt_pair(K(a*a-4*z))] for a in aa]
    return F(prod(rhs-prod(row) for row in product(*roots)))


def direction(y, adjacent=False):
    pts = {}
    for z in map(F,range(2,p-1)):
        w = z+1/z
        if adjacent:
            val = norm([(1+z)*F(b) for b in y],z,1)/(z**12*(1+z)**8)
        else:
            val = norm([(1+z)*F(b) for b in y],z,z)/(z**48*(1+z)**16)
        pts[w]=val
        if len(pts)==22:
            break
    return R.lagrange_polynomial(list(pts.items()))


def good(g,d):
    assert g.degree()==d and g.gcd(g.derivative()).degree()==0 and g(2)*g(-2)


def packets():
    for s in [-1,1]:
        good(direction(sample[:4]+[s-sum(sample[:4])]),17)
    g = direction([1]+sample[:4])
    a = direction(sample[:4],True)
    good(g,17)
    good(a,12)
    assert g%a==0
    b = R.lagrange_polynomial([(u,norm([u*m for m in sample],-F.one(),-F.one()))
                               for u in map(F,range(36))])
    q,r = b.quo_rem(X**16)
    assert not r and q.degree()==14 and q(0) and q.gcd(q.derivative()).degree()==0
    y=list(map(F,[740,804,728,893,694]))
    g=direction(y)
    assert g.degree()==17 and g.gcd(g.derivative()).monic()==X-362
    # Evaluate the norm at just w=362 over its splitting field and
    # interpolate in the first y-coordinate (degree <=32 by the
    # degree-32 product, or pairing the two first-slot roots).
    z=(X**2-362*X+1).roots()
    if z:
        z=z[0][0]
        values=lambda b:norm([(1+z)*a for a in [b]+y[1:]],z,z)
    else:
        L=GF(p**4,'w')
        z=(X**2-362*X+1).roots(L)[0][0]
        def values(b):
            roots=[[(a*(1+z)+s)/2 for s in sqrt_pair((a*(1+z))**2-4*z)]
                   for a in [b]+y[1:]]
            return F(prod(z-prod(row) for row in product(*roots))/(z**48*(1+z)**16))
    f=R.lagrange_polynomial([(b,values(b)) for b in map(F,range(36))])
    assert f.degree()<=32 and f(y[0])==0 and f.derivative()(y[0])
    good(direction([(3-y[0])/(1+y[0])]+[(2*r-sum(y[1:]))/(1+y[0]) for r in y[1:]]),17)
    print("All ordinary, bulk, adjacent and separated direction tests passed.")


def ridges():
    vals = R.one()
    for i,B in enumerate(sample):
        a = sample[:i]+sample[i+1:]
        def normX(x):
            return F(prod(B-sum(row) for row in product(*(sqrt_pair(K(x+c*c)) for c in a))))
        g=R.lagrange_polynomial([(x,normX(x)) for x in map(F,range(12))])
        assert g.degree()==5 and g(0) and g.gcd(g.derivative()).degree()==0
        for f,m in g.factor():
            L=GF(p**(2*f.degree()),'q')
            part=PolynomialRing(L,'X').one()
            for x,_ in f.roots(L):
                roots=[sqrt_pair(x+c*c) for c in a]
                assert all(z[0] for z in roots)
                choices=[row for row in product(*roots) if sum(row)==B]
                assert len(choices)==1
                v=choices[0]
                ell=4*B+4*sum(prod(t) for t in combinations(v,3))/x
                # Independent replay of the spin-product identity.
                scale=x.sqrt()/2
                # Avoid further extensions by checking P*Q through the
                # integer Laurent powers of Y from the paired signs.
                Y=[(r+c)/(2*scale) for r,c in zip(v,a)]
                signs=list(product([-1,1],repeat=4))
                pq=sum(prod(y**((u+w)//2) for y,u,w in zip(Y,s,t))
                       for s in signs for t in signs if prod(s)==1 and prod(t)==-1)
                assert scale*pq==ell
                part*=part.parent().gen()**2-ell**2
            vals*=R([F(t) for t in part.list()])
    assert vals.degree()==50 and vals(0) and vals.gcd(vals.derivative()).degree()==0
    print("All 50 opposite ridge constants are distinct and nonzero.")


def frames():
    E=matrix.identity(QQ,6)
    b=E[0]
    e=list(E.rows()[1:])
    G=diagonal_matrix(QQ,[QQ(4)/3]+[1]*5)
    dot=lambda a,v:a*G*v
    def roots(b,e):
        long=[s*x+t*y for x,y in combinations(e,2) for s,t in product([-1,1],repeat=2)]
        spin=[u*(3*b/4+sum(a*x for a,x in zip(sign,e))/2)
              for sign in product([-1,1],repeat=5) if prod(sign)==1 for u in [-1,1]]
        return sorted(map(tuple,long+spin))
    rr=roots(b,e)
    assert rr==roots(b/2+e[0],[3*b/4-e[0]/2]+[v-sum(e[1:])/2 for v in e[1:]])
    normals=[b,-b]+[s*b/2+t*v for s,t in product([-1,1],repeat=2) for v in e]
    for s in product([-1,1],repeat=6):
        u=s[0]*b/4+sum(a*x for a,x in zip(s[1:],e))/2
        if all(dot(u,vector(QQ,r)).denominator()==1 for r in rr):
            normals.append(u)
    assert len(normals)==54
    faces=[set(r for r in rr if dot(v,vector(QQ,r))==1) for v in normals]
    assert all(len(g)==16 for g in faces)
    count=0
    simplices=0
    edges=[set() for _ in normals]
    for i,j in combinations(range(54),2):
        g=faces[i]&faces[j]
        if g and matrix(QQ,list(g)).rank()==5:
            if len(g)==5:
                simplices+=1
                continue
            assert len(g)==8 and normals[i]-normals[j] in normals
            count+=1
            edges[i].add(j)
            edges[j].add(i)
    assert count==270 and simplices==432
    seen={0}
    while True:
        more=set.union(*(edges[i] for i in seen))-seen
        if not more:
            break
        seen |= more
    assert len(seen)==54 and all(len(g)==10 for g in edges)
    print("Adjacent frame and connectivity through the 270 crosspolytope ridges verified.")


if __name__=='__main__':
    frames()
    packets()
    ridges()
