"""Alcove formula and independent controls. Run with sage -python.

No Weyl group is enumerated. The default run checks direct vertex counts
in rank two, classical generating series, and inverse equations in A3.
To print a particular effective answer, e.g.

    sage -python tools/audit_rho_alcoves.py F4 3 dual
    sage -python tools/audit_rho_alcoves.py E8 1

The integer is d (uniform label, or long label in the dual family).
"""

from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm
import sys

from sage.all import (
    CartanMatrix, GF, PolynomialRing, PowerSeriesRing, QQ, ZZ,
    diagonal_matrix, factorial, matrix, prod, vector
)


def sub(G, indices):
    return G.matrix_from_rows_and_columns(list(indices), list(indices))


def gram(name):
    c = CartanMatrix(name)
    return diagonal_matrix(list(c.symmetrizer()))*matrix(ZZ, c)


def blocks(G):
    left = set(range(G.nrows()))
    while left:
        reached = {left.pop()}
        while True:
            new = {j for j in left if any(G[i,j] for i in reached)}
            if not new:
                break
            reached.update(new)
            left.difference_update(new)
        yield sorted(reached)


def roots(G):
    r = G.nrows()
    all_roots = set(tuple(int(j == i) for j in range(r)) for i in range(r))
    todo = list(all_roots)
    while todo:
        a = todo.pop()
        for j, u in enumerate(G*vector(a)):
            k, rem = divmod(2*u, G[j,j])
            assert not rem
            b = a[:j]+(a[j]-int(k),)+a[j+1:]
            if b not in all_roots:
                all_roots.add(b)
                todo.append(b)
    return [a for a in all_roots if min(a) >= 0]


def freeze(G):
    return tuple(tuple(row) for row in G)


@lru_cache(None)
def order(key):
    # Orbit-stabilizer on a dominant root, keeping its parabolic.
    if not key:
        return 1
    G = matrix(ZZ, key)
    pieces = list(blocks(G))
    if len(pieces) > 1:
        return prod(order(freeze(sub(G, I))) for I in pieces)
    pos = roots(G)
    v = vector(max(pos, key=sum))
    length = v*G*v
    size = 2*sum(int(vector(b)*G*vector(b) == length) for b in pos)
    I = [i for i, c in enumerate(G*v) if not c]
    return size*order(freeze(sub(G, I)))


def scales(G, dual):
    return [int(max(G.diagonal())//e) if dual else 1 for e in G.diagonal()]


def component(G, eps, D):
    # G is original Gram, H is the scaled Gram.
    r = G.nrows()
    E = diagonal_matrix(eps)
    H = E*G*E
    marks = vector(max(roots(H), key=sum))
    theta = E*marks
    eps0 = gcd(*map(int, theta))
    index = int(prod(QQ(2)/x for x in H.diagonal())*H.det())
    T = matrix(ZZ, [list(row) for row in diagonal_matrix([1]*r)]+[list(-marks)])
    A = T*H*T.transpose()
    total = QQ(0)
    for size in range(r+1):
        for I in combinations(range(r+1), size):
            free = [i for i in range(r) if i not in I]
            count = prod(D*eps[i] for i in free)
            if r in I:
                mod = D*eps0
                if gcd(mod, *(int(marks[i]) for i in free)) != 1:
                    continue
                count, rem = divmod(count, mod)
                assert not rem
            total += QQ((-1)**size*count)/order(freeze(sub(A, I)))
    result = total*order(freeze(G))/index
    assert result in ZZ and result > 0
    return int(result)


def chambers(G, eps, D):
    return prod(component(sub(G, I), [eps[i] for i in I], D) for I in blocks(G))


def degree(name, d, dual=False):
    assert d >= 1
    D = d+1
    G = gram(name)
    eps = scales(G, dual)
    A = matrix(QQ, CartanMatrix(name))
    coeff = A.inverse()*vector([e*D-1 for e in eps])
    q = lcm(*(int(x.denominator()) for x in coeff))
    W = order(freeze(G))
    terms = []
    for i, c in enumerate(coeff):
        I = [j for j in range(G.nrows()) if j != i]
        g = sub(G, I)
        a = chambers(g, [eps[j] for j in I], D)
        facets = W//order(freeze(g))
        h = int(c.denominator()*c)
        eff = a*q//int(c.denominator())
        terms.append((i+1, facets, h, eff))
    m = sum(f*h*a for _, f, h, a in terms)
    return q, m, (2*G.nrows()-2)*m//q, terms


def direct_vertex(name, D, dual):
    # Enumerate intersections of circles by solving all 2-by-2 systems.
    # Each rank-two central characteristic constant has absolute value
    # one less than the number of distinct directions meeting there.
    G = gram(name)
    n = max(G.diagonal())
    lines = []
    for a in roots(G):
        e = n//(vector(a)*G*vector(a)) if dual else 1
        lines += [(a, QQ(k)/(D*e)) for k in range(1, D*e)]
    at = {}
    for (a,x), (b,y) in combinations(lines, 2):
        det = a[0]*b[1]-a[1]*b[0]
        if not det:
            continue
        # The two extra unit shifts generate all lifts modulo the periods.
        for j, k in product(range(abs(det)), repeat=2):
            u = ((x+j)*b[1]-(y+k)*a[1])/det
            v = (a[0]*(y+k)-b[0]*(x+j))/det
            at.setdefault((u-u.floor(), v-v.floor()), set()).update([a,b])
    assert sum(len(x)-1 for x in at.values()) == chambers(G, scales(G, dual), D)


def classical(n, D, kind, dual=False):
    # Independent Euler count by equality partitions of Dth powers.
    S = PowerSeriesRing(QQ, 'x', default_prec=n+2)
    x = S.gen()
    E = x.exp()
    if dual:
        if kind == 'B':
            series = E/(1+D*((2*x).exp()-1))
        else:
            assert kind == 'C'
            series = (2*E-1)*(1+2*D*x)/(2*(1+2*D*((2*x).exp()-1)))
        return (-1)**n*factorial(n)*series[n]
    if kind == 'A':
        return (-1)**(n-1)*factorial(n)*(1+D*(E-1)).log()[n]/D
    delta = int(D % 2 == 0)

    def end(sign):
        if kind == 'B' and sign == 1:
            return E
        return 1+D*x*int(kind != 'C')+(1+sign*delta)*(
            E-1-x*int(kind != 'C'))

    series = end(1)*end(-1)/(1+D*((2*x).exp()-1))
    return (-1)**n*factorial(n)*series[n]/(1 if kind == 'B' else 2)


def direct_a3():
    # One nonsymmetric affine specialization modulo a prime. Use a basis
    # of the effective character lattice and invert only the torus product.
    K = GF(1000003)
    R = PolynomialRing(K, names='x,y,z,t')
    x,y,z,t = R.gens()
    f = (1+x)*(1+y)*(x+z*z)*(1+x*y)*(x+y*z*z)*(1+y*z*z)
    den = x*x*y*y*z**3

    def d(p,u):
        return u*p.derivative(u)-{x: 2, y: 2, z: 3}[u]*p

    G = [d(f,u) for u in (x,y,z)]
    H = matrix(R, 3, 3, lambda i,j: d(G[i], R.gen(j)))
    k, rem = H.det().quo_rem(f)
    assert not rem
    c = [7,11,13]
    G = [p-a*den for p,a in zip(G, [228,319,485])]
    for equations, expected in [
        (G, 96),
        ([k]+[c[0]*G[j]-c[j]*G[0] for j in (1,2)], 384),
    ]:
        I = R.ideal(equations+[t*x*y*z-1])
        B = I.groebner_basis(algorithm='libsingular:std')
        assert R.ideal(B).vector_space_dimension() == expected


def checks():
    for name in ('A2', 'B2', 'C2', 'G2'):
        for D in (2,3,4):
            for dual in (False,True):
                direct_vertex(name, D, dual)
    print('24 direct rank-two compact arrangement counts agree.')
    for kind, low in [('A', 2), ('B', 2), ('C', 2), ('D', 4)]:
        for n in range(low, 8):
            G = gram(kind+str(n-int(kind == 'A')))
            for D in (2,3,4,5):
                assert chambers(G, scales(G, False), D) == classical(n, D, kind)
                if kind in ('B','C'):
                    assert chambers(G, scales(G, True), D) == classical(n, D, kind, True)
    print('Independent classical power-series counts agree through seven letters.')
    assert degree('A3', 1)[:3] == (2,96,192)
    direct_a3()
    print('A3 direct finite-field sheet and interior ramification lengths 96 and 384.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    if len(sys.argv) == 1:
        checks()
    else:
        name, d = sys.argv[1:3]
        dual = sys.argv[3:] == ['dual']
        assert gram(name).nrows() >= 3
        assert not dual or name[0] in 'BCF'
        q, m, deg, data = degree(name, int(d), dual)
        print('q, effective sheets, reduced branch degree assuming q ordinary folds')
        print(q, m, deg)
        print('omitted node, number of facets, effective height, effective angular chambers')
        for row in data:
            print(*row)
