"""Check the moving-face obstructions by global rational gcd, with SageMath."""
from sage.all import QQ, ZZ, CartanMatrix, RootSystem, PolynomialRing, vector, prod

C = CartanMatrix("F4")
roots = [tuple(map(ZZ,a.to_vector()))
         for a in RootSystem("F4").root_lattice().positive_roots()]
R = PolynomialRing(QQ, names=("x","y"))
x,y = R.gens()


def dx(f):
    return x*f.derivative(x)


def dy(f):
    return y*f.derivative(y)


def at_edge(g,order):
    # Remove pure powers of y and specialize.
    while not g(x,0):
        g = g // y
    D = PolynomialRing(QQ, "z")
    return D(g(D.gen(),0)).gcd(D.cyclotomic_polynomial(order)).degree()


def check(labels, center, order):
    i,j,k,l = ((1,0,2,3) if center==2 else (2,3,1,0))
    P,p,q,h = (labels[u] for u in (i,j,k,l))
    m = -C[i,k]
    assert P % order==m*q % order==0 and p % order
    a = C.inverse()*vector(ZZ,labels)
    b = C.inverse()*vector(ZZ,[v-1 for v in labels])
    assert len(a)==4
    # Entire numerator by a direct orbit traversal in the simple root basis.
    todo = [(a,1)]
    seen = set()
    g0 = gq = R.zero()
    while todo:
        v,sign = todo.pop()
        if tuple(v) in seen:
            continue
        seen.add(tuple(v))
        assert len(seen)<=1152
        d = vector(ZZ,a-v)
        if not d[l]:
            mon = sign*x**d[i]*y**d[j]
            if not d[k]:
                g0 += mon
            if d[k]==q:
                gq += mon
        for u,c in enumerate(C*v):
            w = vector(QQ,tuple(v))
            w[u] -= c
            todo.append((w,-sign))
    assert len(seen)==1152
    L = sum(x**v[i]*y**v[j] for v in roots if v[k]==1 and not v[l])
    assert L == (1+x+x*y if i==1 else 1+x+x*y+x*x+x*x*y+x*x*y*y)
    den = prod(1-x**v[i]*y**v[j] for v in roots if not v[k] and not v[l])
    g,rem = g0.quo_rem(den)
    assert not rem
    # No character branch approaching the chosen edge has zero displacement
    # identically in y. No Taylor expansions in y enter this gcd.
    assert at_edge(g,order)>0 and not at_edge(g.gcd(gq),order)
    hx,hy = dx(g),dy(g)
    xx = dx(hx)*g-hx**2
    xy = dy(hx)*g-hx*hy
    yy = dy(hy)*g-hy**2
    K,rem = (xx*yy-xy*xy).quo_rem(g)
    assert not rem
    assert at_edge(K,order)>0 and not at_edge(K.gcd(g),order)
    assert not at_edge(K.gcd(xx),order)
    # On a simple curvature component take k=(-xy,xx). Test the exact
    # mixed obstruction before local specialization by clearing denominators.
    value = (-xy*(b[k]*g*dx(L)-(b[i]*g-hx)*L)
             +xx*(b[k]*g*dy(L)-(b[j]*g-hy)*L))
    assert not at_edge(K.gcd(value),order)
    print(labels,"center",center,"order",order,"global gcd tests passed",flush=True)


if __name__=="__main__":
    check((2,3,3,2),2,3)
    check((2,3,3,2),3,3)
    check((3,2,4,3),3,4)
    check((2,3,12,2),3,3)
    check((3,4,4,3),2,4)
