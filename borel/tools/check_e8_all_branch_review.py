"""Independent exact verification for E8_ALL_BRANCH_REVIEW.md.

Run with sage -python. All constructions start in Euclidean coordinates.
The cones use exact PPL and the stationary tests use ideals over QQ.
"""

from collections import Counter
from itertools import combinations, product
from math import comb, prod

from sage.all import (QQ, ZZ, Graph, PolynomialRing, Polyhedron, gcd,
                      identity_matrix, matrix, vector)


I = tuple(range(8))
E = identity_matrix(QQ, 8)
ALPHA = matrix(QQ, [(E[0]+E[7]-sum(E[i] for i in range(1, 7)))/2,
                    E[0]+E[1]] + [E[i+1]-E[i] for i in range(6)])
OMEGA = ALPHA.inverse().transpose()
C = ALPHA*ALPHA.transpose()


def roots():
    vectors = [a*E[i]+b*E[j] for i, j in combinations(I, 2)
               for a, b in product((-1, 1), repeat=2)]
    vectors += [vector(QQ, x)/2 for x in product((-1, 1), repeat=8)
                if prod(x) == 1]
    data = matrix(QQ, vectors)*OMEGA.transpose()
    assert data.change_ring(ZZ) == data
    assert all(min(v) >= 0 or max(v) <= 0 for v in data.rows())
    return [v for v in data.rows() if min(v) >= 0]


def facets(layer):
    cone = Polyhedron(rays=layer, ambient_dim=8, base_ring=QQ, backend='ppl')
    assert cone.dim() == 8 and cone.n_rays() == len(layer)
    for h in cone.inequality_generator():
        assert not h.b()
        v = h.A().change_ring(ZZ)
        assert gcd(v) == 1
        yield v


def cloud(component, section):
    """Project one parent's first roots onto an angular component."""
    basis = ALPHA.matrix_from_rows(component)
    B = basis*(basis.transpose())
    proj = basis.transpose()*B.inverse()*basis
    X = matrix(QQ, section)*ALPHA*proj
    orbit = list(set(map(tuple, X.rows())))
    assert sum(X.rows()).is_zero()
    if len(orbit) == 1:
        return None
    d = len(component)
    lengths = {vector(v)*vector(v) for v in orbit}
    length, = lengths
    assert X.rank() == d
    # A single minuscule orbit, read off from the simple pairings.
    pairings = set(map(tuple, (X*basis.transpose()).rows()))
    assert len(orbit) == len(pairings)
    assert all(max(map(abs, v)) <= 1 for v in pairings)
    top, = [v for v in pairings if min(v) >= 0]
    assert sum(top) == 1
    return len(orbit), component[top.index(1)], length/d


def check_A(graph, parents):
    d = ZZ(graph.order())
    n = d+1
    assert max(graph.degree()) <= 2
    start = next(j for j in graph if graph.degree(j) <= 1)
    degrees = {}
    for i, (size, node, var) in parents.items():
        k = graph.distance(start, node)+1
        assert size == comb(n, k) and var == k*(n-k)/(n*d)
        degrees[i] = k
    if min(degrees.values()) == max(degrees.values()) in (1, n-1):
        return None
    js = sorted(degrees.values())
    js = min(js, sorted(n-j for j in js))
    assert 3 <= n <= 7
    if len(js) == 1:
        assert n == 5 and js == [2]
    elif len(js) == 2:
        assert js[0] == 1 and 2 <= js[1] < n
    else:
        assert js in ([1, 1, n-1], [1, 2, n-1])
    return 'A', n, set(parents)


def check_D(graph, parents):
    n = ZZ(graph.order())
    assert 4 <= n <= 6 and len(parents) <= 2
    assert len({t[1] for t in parents.values()}) == len(parents)
    fingerprint = sorted((size, var) for size, _, var in parents.values())
    if len(parents) == 1:
        assert n == 5 and fingerprint == [(16, QQ(1)/4)]
    else:
        assert fingerprint == [(2*n, 1/n), (2**(n-1), QQ(1)/4)]
    return 'D', n, set(parents)


def all_supports():
    positive = roots()
    assert len(positive) == 120 and abs(ALPHA.det()) == 1
    graph = Graph([I, lambda i, j: C[i, j] == -1])
    A = OMEGA*OMEGA.transpose()
    mixed = independent = 0
    mins, ratios, shared = [], [], set()
    for size in range(2, 9):
        for S in combinations(I, size):
            layer = [r for r in positive if sum(r[i] for i in S) == 1]
            if len(layer) == 8:
                continue
            mixed += 1
            U = matrix(QQ, list(facets(layer)))
            for j in S:
                assert min(U*A[j]) > 0
                bound = sum(U*A[j])
                mins.append(bound)
                ratios.append(sum(A[j])/bound)
            if graph.subgraph(S).size():
                continue
            independent += 1
            hard = []
            for h in graph.subgraph(set(I)-set(S)).connected_components():
                H = graph.subgraph(h)
                parents = {}
                for j in S:
                    c = cloud(h, [r for r in layer if r[j]])
                    if c:
                        parents[j] = c
                result = (check_D if max(H.degree()) == 3 else check_A)(H, parents)
                if result:
                    hard.append(result)
                if len(parents) == size == 2:
                    i, j = S
                    q = parents[i][-1]/parents[j][-1]
                    if q.is_square():
                        # (a_i/a_j)^2 = 1/q is impossible on positive labels.
                        v = [A[i, k]*q.sqrt()-A[j, k] for k in S]
                        assert any(v) and prod(v) >= 0
            if len(hard) > 1:
                assert len(hard) == 2
                assert ('A', 3, {4, 7}) in hard
                assert hard[0][-1] & hard[1][-1] == {4}
                shared.add(tuple(i+1 for i in S))
    assert mixed == 225 and independent == 49
    assert shared == {(5, 8), (1, 5, 8), (1, 2, 5, 8)}
    assert min(mins) == 25 and max(ratios) == QQ(91)/48
    print('Euclidean roots, covariance and angular clouds verified.')
    print('PPL facets on 225 mixed supports verified:', min(mins), max(ratios))


def elementary():
    for n in range(2, 7):
        for k in range(1, n//2+1):
            R = PolynomialRing(QQ, n+1, 'x')
            *x, h = R.gens()
            f = sum(prod(a) for a in combinations(x, k))
            ideal = R.ideal([f.derivative(t) for t in x] + [prod(x)*h-1])
            assert 1 in ideal
    R = PolynomialRing(QQ, 6, 'x')
    *x, z = R.gens()
    f = sum(prod(a) for a in combinations(x, 2))
    d = [t*f.derivative(t) for t in x]
    J = R.ideal([t-d[0] for t in d[1:]] + [prod(x)-1, z-f])
    assert (z**5-10**5)*(16*z**5+5**5) in J
    K = J+R.ideal(z**5-10**5)
    assert all(t-x[0] in K for t in x)
    print('Elementary face and e2 stationary ideals verified.')


def spin():
    for n in (4, 5, 6):
        vertices = [v for v in product((-1, 1), repeat=n) if prod(v) == 1]
        P = Polyhedron(vertices=vertices, base_ring=ZZ, backend='ppl')
        data = Counter()
        for d in range(n):
            for face in P.faces(d):
                x = [tuple(v) for v in face.vertices()]
                if len(x) > d+1:
                    fixed = sum(len(set(col)) == 1 for col in zip(*x))
                    data[d, len(x), fixed] += 1
        assert data == {
            4: {},
            5: {(4, 8, 1): 10},
            6: {(4, 8, 2): 60, (5, 16, 1): 12},
        }[n]
    R = PolynomialRing(QQ, 6, 'x')
    *x, h = R.gens()
    f = sum(prod(a) for k in (1, 3, 5) for a in combinations(x, k))
    t = prod(x)
    J = R.ideal([2*y*f.derivative(y)-f for y in x] + [h*t*f-1])
    assert J.dimension() == 0 and J.vector_space_dimension() == 34
    assert (f**4-16**4*t**2)*(27*f**4+16**4*t**2) in J
    K = J+R.ideal(f**4-16**4*t**2)
    assert x[0]**2-1 in K and all(y-x[0] in K for y in x)
    print('Spin faces and stationary D5 ideal verified.')


if __name__ == '__main__':
    all_supports()
    elementary()
    spin()
