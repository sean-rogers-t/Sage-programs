"""Uniform odd branch for all regular F4 characters. Run with SageMath."""
from itertools import product
from math import comb, factorial
from functools import lru_cache
from sage.all import QQ, ZZ, GF, PolynomialRing, vector, matrix, prod

simple = matrix(QQ, [[0,1,-1,0],[0,0,1,-1],[0,0,0,1],
                     [QQ(1)/2,-QQ(1)/2,-QQ(1)/2,-QQ(1)/2]])
fund = matrix([2*v/v.dot_product(v) for v in simple]).inverse().transpose()
axis = vector(QQ,[2,0,0,0])
rho = vector(QQ,[1]*4)*fund
roots = [vector(QQ,x) for x in product(range(-1,2),repeat=4)
         if sum(u*u for u in x) in [1,2]]
roots += [vector(QQ,x)/2 for x in product([-1,1],repeat=4)]
positive = [a for a in roots if a*rho>0]
orbit = [2*a for a in roots if a*a==1]
assert len(positive)==len(orbit)==24 and rho*rho==39
R = PolynomialRing(QQ, 't')
t = R.gen()


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def actual(labels):
    return tuple(dot(labels,col) for col in fund.columns())


data = [(u, (-1)**sum(a*u<0 for a in positive),
         [a for a in positive if not a*u]) for u in orbit]
assert all(len(roots)==9 for _,_,roots in data)


@lru_cache(None)
def alternant(labels):
    x = vector(QQ,actual(labels))
    h = ZZ(x*axis)
    p = [0]*(2*h+1)
    for u,sgn,orth in data:
        p[h+ZZ(x*u)] += sgn*prod(a*x for a in orth)
    # Transverse B3 has dimension 21 and is irreducible on the transverse space.
    transverse = [c*(x*x-QQ((i-h)**2)/4)/21 for i,c in enumerate(p)]
    return h,R(p),R(transverse)


@lru_cache(None)
def ungrouped(labels):
    """Independent transverse derivatives from all 1152 Weyl elements."""
    x = vector(QQ,actual(labels))
    h = ZZ(x*axis)
    b = vector(QQ,[0,1,2,4])
    p = [0]*(2*h+1)
    u = [0]*(2*h+1)
    todo = [(x,1)]
    seen = set()
    while todo:
        v,sgn = todo.pop()
        key = tuple(v)
        if key in seen:
            continue
        seen.add(key)
        i = h+ZZ(v*axis)
        p[i] += sgn*(v*b)**9
        u[i] += sgn*(v*b)**11
        for alpha in simple:
            todo.append((v-2*(v*alpha)/(alpha*alpha)*alpha,-sgn))
    assert len(seen)==1152
    pp = R(p)
    uu = R(u)*2/(11*10*(b*b))
    _,f,g = alternant(labels)
    assert pp and pp*f[0]==f*pp[0] and uu*f[0]==g*pp[0]
    return h,pp,uu


def source_moments(labels,n):
    h,p,_ = alternant(labels)
    arr = [sum(v*(i-h)**(15+2*j) for i,v in enumerate(p)) for j in range(n+1)]
    return [QQ(v)*factorial(15)*factorial(2*j)/(arr[0]*factorial(15+2*j))
            for j,v in enumerate(arr)]


def basis(j, x):
    q = dot(x,x)
    s = {k:sum(dot(x,a)**k for a in positive if a*a==2)
         for k in (6,8,12) if k<=2*j}
    res = []
    for a,b,c in product(range(j//3+1),range(j//4+1),range(j//6+1)):
        l = j-3*a-4*b-6*c
        if l>=0:
            res.append(q**l * s.get(6,1)**a * s.get(8,1)**b * s.get(12,1)**c)
    return res


def moments(n=6):
    test = [(1,)*4]+[tuple(1+int(i==j) for j in range(4)) for i in range(4)]
    vals = [source_moments(x,n) for x in test]
    for v in test:
        ungrouped(v)
    P = PolynomialRing(QQ,names=('u','v','w','y'))
    x = actual(tuple(2+v for v in P.gens()))
    m = []
    bounds = {}
    for j in range(n+1):
        mat = matrix(QQ,[basis(j,actual(v)) for v in test])
        assert mat.rank()==mat.ncols()
        c = mat.solve_right(vector(QQ,[v[j] for v in vals]))
        raw = dot(c,basis(j,x))
        m.append(raw-sum(comb(2*j,2*l)*m[l]*vals[0][j-l] for l in range(j)))
        if j:
            d = m[1]**j
            assert len(d.dict())==comb(4+2*j,4) and min(d.coefficients())>0
            a = m[j].dict()
            ratios = [a.get(i,0)/v for i,v in d.dict().items()]
            bounds[2*j] = min(ratios),max(ratios)
            print(2*j, bounds[2*j], list(map(float,bounds[2*j])))
    assert m[1]==(dot(x,x)-39)/13
    return m,bounds


def bcoeff(p,lo,hi,n):
    """Bernstein coefficients of p on [lo,hi] in degree n."""
    a = p(lo+(hi-lo)*t)
    return [sum(a[k]*comb(i,k)/comb(n,k) for k in range(i+1))
            for i in range(n+1)]


def peak(m):
    # Simultaneously bound by the coefficients of m_j m_1^(5-j).
    u,v,z = QQ(108)/100, QQ(145)/100, QQ(196)/100
    goal = QQ(3)/5
    den = (m[1]**5).dict()
    co = [(m[j]*m[1]**(5-j)).dict() for j in range(6)]
    powers = [(-1)**j * t**(2*j+1)/factorial(2*j+1) for j in range(5)]
    forms = [[v(1) if j<4 else 0 for j,v in enumerate(powers)]]
    for lo,hi,sgn in [(u,v,-1),(v,z,1)]:
        for l in range(8):
            a,b = (lo+(hi-lo)*i/8 for i in (l,l+1))
            r = [bcoeff(p if sgn==1 else p.derivative(),a,b,9) for p in powers]
            forms.extend(zip(*r))
    extreme = [None]*len(forms)
    for key,d in den.items():
        coeff = [q.get(key,0)/d for q in co[1:]]
        for i,row in enumerate(forms):
            val = dot(row,coeff)
            if extreme[i] is None or (val<extreme[i] if i==0 else val>extreme[i]):
                extreme[i] = val
    print("Taylor",float(extreme[0]),float(max(extreme[1:81])),float(max(extreme[81:])))
    assert extreme[0]>QQ(612)/1000
    assert max(extreme[1:81]) < -QQ(74)/1000
    assert max(extreme[81:]) < QQ(529)/1000
    assert QQ(76)/27-u*u*(QQ(14534)/1071)/6>0
    assert 1-u*u*(QQ(26)/9)/6>0 and z/4<goal
    c = QQ(108)/100
    assert c<goal*(z-z**3/(6*9))
    assert (8*c)**2 < goal**2*15*15


def small(labels):
    a,p,q = alternant(tuple(i+1 for i in labels))
    b,r,s = alternant((1,1,1,1))
    h = a-b
    f,rem = p.quo_rem(r)
    assert not rem and f.degree()==2*h and f==f.reverse()
    transverse,rem = (q-f*s).quo_rem(r)
    assert not rem and transverse==transverse.reverse(2*h)
    assert 4*transverse(1)==sum(v*(i-h)**2 for i,v in enumerate(f))
    g = t*f.derivative()-h*f
    j = t*g.derivative()-h*g
    # Second check over Q. A simple root of the value resultant corresponds
    # to just one simple critical argument. Remove zero and transverse failures.
    ungrouped(tuple(i+1 for i in labels))
    def values(p):
        return R.lagrange_polynomial([(QQ(i), p.resultant(g-i*t**h))
                                      for i in range(p.degree()+1)])
    val = values(j)
    assert val.degree()==j.degree()
    bad = values(j.gcd(transverse))
    good = val.squarefree_part() // val.squarefree_part().gcd(val.derivative()*bad*t)
    assert good.degree()>0
    from sage.all import prime_range
    for prime in prime_range(1009,2000):
        K = GF(prime)
        G,J,T = (v.change_ring(K) for v in (g,j,transverse))
        if not J[0] or J.degree()!=2*h:
            continue
        X = J.parent().gen()
        for root,mul in J.roots():
            if mul==1 and G(root) and T(root):
                if J.gcd(G-G(root)/root**h*X**h).monic()==X-root:
                    print("small",labels,prime,root)
                    return
    raise ValueError(labels)


def small_cases():
    assert min(dot(u,rho) for u in fund.rows())==QQ(11)/2
    # One increment costs at least 4*(11/2), so all needed labels are <=4.
    for labels in product(range(1,5),repeat=4):
        x = actual(tuple(i+1 for i in labels))
        if (dot(x,x)-39)/13<15:
            small(labels)


if __name__=="__main__":
    small_cases()
    m,bounds = moments(5)
    peak(m)
