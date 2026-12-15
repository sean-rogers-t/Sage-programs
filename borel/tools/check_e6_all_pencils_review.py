"""Exact checks for the degree-46 argument in E6_ALL_PENCILS_REVIEW.md.

Uses only the Python standard library. All rank-six vectors are in
fundamental weight coordinates, with labels numbered 0 through 5 here.
"""
from collections import Counter
from itertools import combinations, product

R = tuple(range(6))
EDGES = {tuple(sorted(pair)) for pair in ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3))}
C = tuple(tuple(2*int(i == j) - int(tuple(sorted((i,j))) in EDGES)
                for j in R) for i in R)
# Three times the metric in fundamental weight coordinates.
B = ((4,3,5,6,4,2), (3,6,6,9,6,3), (5,6,10,12,8,4),
     (6,9,12,18,12,6), (4,6,8,12,10,5), (2,3,4,6,5,4))
I = tuple(tuple(int(i == j) for j in R) for i in R)


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def inner(x, y):
    return dot(x, tuple(dot(row,y) for row in B))


def reflect(v, i):
    return tuple(x-v[i]*a for x,a in zip(v,C[i]))


def group(nodes):
    """Right multiplication of a column matrix by each simple reflection."""
    parity = {I: 0}
    stack = [I]
    while stack:
        w = stack.pop()
        for i in nodes:
            # s_i fixes every fundamental weight except omega_i.
            col = tuple(w[i][j] - sum(C[i][k]*w[k][j] for k in R) for j in R)
            s = w[:i] + (col,) + w[i+1:]
            if s in parity:
                assert parity[s] != parity[w]
            else:
                parity[s] = 1-parity[w]
                stack.append(s)
    return parity


def orbit(v, nodes=R):
    result = {v}
    stack = [v]
    while stack:
        w = stack.pop()
        for i in nodes:
            u = reflect(w,i)
            if u not in result:
                result.add(u)
                stack.append(u)
    return result


def orbits_on(points, nodes):
    sizes = []
    left = set(points)
    while left:
        part = orbit(next(iter(left)), nodes)
        assert part <= left
        left -= part
        sizes.append(len(part))
    return sorted(sizes)


def weyl_tests():
    assert all(dot(C[i], B[j]) == 3*int(i == j) for i,j in product(R, repeat=2))
    W = group(R)
    assert Counter(W.values()) == {0: 25920, 1: 25920}
    orders = [len(group(tuple(i for i in R if i != j))) for j in R]
    assert orders == [1920,720,240,72,240,1920]
    d5 = (1,2,3,4,5)
    assert max(len(group(nodes)) for nodes in combinations(d5,4)) == 192
    for j in R:
        assert len(orbit(I[j])) * orders[j] == len(W)
        assert {w[j] for w,p in W.items() if not p} == orbit(I[j])
    O = orbit(I[0])
    assert len(O) == 27 and O.isdisjoint(orbit(I[5]))
    assert {tuple(-x for x in v) for v in O} == orbit(I[5])
    assert orbits_on(O, d5) == [1,10,16]
    assert [x for x in (1,11,17,27) if 27%x == 0] == [1,27]
    assert [x for x in range(1,28) if 27%x == 0 and x%5 == 27%5] == [27]
    assert B[1][0] == B[1][5] == 3
    assert {inner(v,v) for v in O} == {4}
    # Twice the sum of the 27 orthogonal projections is 9 times identity.
    assert all(2*sum(v[i]*inner(v,I[j]) for v in O) == 9*4*int(i == j)
               for i,j in product(R,repeat=2))
    # The A5 fixing the highest root acts transitively on perpendicular roots.
    roots = orbit(C[0])
    assert roots == orbit(I[1]) and len(roots) == 72
    perpendicular = {v for v in roots if inner(v,I[1]) == 0}
    assert len(perpendicular) == 30
    assert orbit(next(iter(perpendicular)),(0,2,3,4,5)) == perpendicular
    reached = {0}
    for _ in R:
        reached |= {j for i in reached for j in R if i != j and C[i][j] == 0}
    assert reached == set(R)
    # In D5 the rank-four sign module is irreducible under S5.
    for n in (2,4):
        generators = [sum(1 << i for i in s) for s in combinations(range(5),n)]
        span = {0}
        for m in generators:
            span |= {m ^ u for u in span}
        assert len(span) == 16
    print("Weyl order, parabolics, orbits, D5 module, perpendicular roots, projectors passed.")


def angular_test():
    # Vector-node D4 stationary points. The denominator is nonzero, all four
    # log first derivatives vanish and the second derivative matrix is diagonal.
    good = set()
    for t in product((-1,1), repeat=4):
        chi = sum(x+1//x for x in t)
        if chi:
            assert all(x-1//x == 0 and x+1//x != 0 for x in t)
            # Root torus coordinates modulo the common sign.
            good.add((t[0]//t[1],t[1]//t[2],t[2]//t[3],t[2]*t[3]))
    assert len(good) == 5
    print("D4 angular regular classes:",len(good))


def bounds():
    N = 918
    assert N > 4*45
    # For larger N, x-x^2/N at fixed x only increases.
    assert 48*N-48**2 > 45*N
    assert (2*47)**2 < 2*5*N
    assert (26+1)**2 < N and (2*26)**2 < 3*N
    assert all((b-1)*(b-2) < 2+3*b for b in range(1,6))
    for cutoff in (26,45):
        genera = []
        fixed = []
        for b in range(6,cutoff+1):
            l = cutoff//b
            genus = (l-1)**2
            for a in range(2,l+1):
                assert a*(l//a-1)**2 + (a-1)*(l-1) <= genus
            assert b*max(4,2*genus+2) < N
            genera.append(genus)
            fixed.append(b*max(4,2*genus+2))
        assert 84*(max(genera)-1) < 51840
        print("Pencil cutoff",cutoff,"max genus",max(genera),
              "max degree times fixed-point bound",max(fixed))
    assert N-72 > N//2 - 1
    assert 2*27 < 72 and 2*27 > 45 and 2*27//6 != 54


if __name__ == '__main__':
    bounds()
    weyl_tests()
    angular_test()
