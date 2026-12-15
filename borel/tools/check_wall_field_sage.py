"""Second exact implementation. Run with sage -python."""
from random import Random
from sage.all import GF, PolynomialRing, RootSystem, ZZ, matrix, vector, prod

k = GF(65521)
m = 17
R = PolynomialRing(k,"z")
z = R.gen()


def data(A, roots, labels):
    shift = m * A.inverse() * labels
    return shift, [b for b in roots if labels.dot_product(b)>0]


def jet(K, item, xs):
    # Direct second jets of exp(m v) times all inverse denominator factors.
    # Normalize the constant value of the initial exponential to one.
    shift, roots = item
    f = K.one()
    d = vector(K,shift)
    h = d.column() * d.row()
    den = K.one()
    for beta in roots:
        u = prod(x**b for x,b in zip(xs,beta))
        if u==1:
            raise ZeroDivisionError
        q = 1-u
        den *= q
        # Solve (1-u exp(-beta)) * new_jet = old_jet by the product rule.
        f /= q
        b = vector(K,beta)
        d = (d - u*f*b)/q
        h = (h + u*((f*b-d).column()*b.row()-b.column()*d.row()))/q
    return d,h,den


def check_vertical(A, roots, v):
    if v[0]:
        v -= A.column(0)
    j = max(j for j,a in enumerate(v) if a)
    vertices = (v,v-v[j]*A.column(j))
    K = R.fraction_field()
    xs = [K(z)] + [K(a) for a in [11,17,23,29,31,41,43][:len(v)-1]]
    out = R.zero()
    for w in vertices:
        a = data(A,roots,w)
        t = sum(abs(b[0]) for b in a[1])
        neg = sum(-b[0] for b in a[1] if b[0]<0)
        d,h,den = jet(K,a,xs)
        # det(h/f) * cleared_den^2.
        g = R(h.det()*den**len(w)*(den*z**neg)**2)
        assert g.degree()==2*t and g[0]
        out = out.gcd(g)
    assert out.degree()==0


def check_edge(A, roots, v, i):
    n = len(v)
    a = data(A,roots,v)
    b = data(A,roots,v-A.column(i))
    rng = Random(103*n+i)
    seen = {}
    for j in range(400):
        xs = [k(rng.randrange(1,65521)) for _ in v]
        try:
            d,H,_ = jet(k,a,xs)
            e,G,_ = jet(k,b,xs)
        except ZeroDivisionError:
            continue
        p = (H.change_ring(R)+z*G.change_ring(R)).det()
        if p.degree()!=n or not p[0] or not p.is_squarefree():
            continue
        typ = sorted(f.degree() for f,u in p.factor())
        if typ==[n]:
            assert matrix(k,[d,e]).rank()==2
            assert matrix(k,[H.solve_right(d),G.solve_right(e)]).rank()==2
            seen["transitive"] = j
        if typ==[1,n-1]:
            seen["two_transitive"] = j
        if [t for t in typ if t%2==0]==[2]:
            seen["swap_power"] = j
        if len(seen)==3:
            return seen
    raise AssertionError("Missing specialization")


if __name__=="__main__":
    for r in (6,7,8):
        rs = RootSystem(["E",r])
        A = rs.cartan_type().cartan_matrix().change_ring(ZZ)
        roots = [b.to_vector() for b in rs.root_lattice().roots()]
        for i in range(r):
            v = vector(ZZ,[int(i==j) for j in range(r)])
            check_vertical(A,roots,v)
            print("E",r,"node",i+1,check_edge(A,roots,v,i),flush=True)

