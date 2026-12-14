"""Exact independent lower-bound enumeration for E6_ALL_GROWTH_REVIEW.md."""
from itertools import product
from math import prod

V = frozenset(range(1, 7))
E = ((1, 3), (3, 4), (4, 5), (5, 6), (2, 4))
N = {i: frozenset(b if a == i else a for a,b in E if i in (a,b)) for i in V}
ENDS = {i for i in V if len(N[i]) == 1}
C = tuple(tuple(2 if a == b else -int(a in N[b]) for b in sorted(V)) for a in sorted(V))
B = ((4, 3, 5, 6, 4, 2), (3, 6, 6, 9, 6, 3), (5, 6, 10, 12, 8, 4),
     (6, 9, 12, 18, 12, 6), (4, 6, 8, 12, 10, 5), (2, 3, 4, 6, 5, 4))
assert all(sum(x*y for x,y in zip(row,col)) == 3*(i==j)
           for i,row in enumerate(B) for j,col in enumerate(C))


def components(U):
    while U:
        part = {min(U)}
        while (new := (set.union(*(set(N[i]) for i in part)) & U) - part):
            part |= new
        yield frozenset(part)
        U = U - part


def paths(U):
    def visit(path):
        yield path
        for j in sorted((N[path[-1]] & U) - set(path)):
            yield from visit(path + (j,))
    for i in sorted(U):
        yield from visit((i,))


def order(U):
    from math import factorial
    if any(len(N[i] & U) == 3 for i in U):
        assert len(U) == 5
        return 2**4 * factorial(5)
    return factorial(1 + len(U))


LEV = {j: tuple(components(V - {j})) for j in V}
ORB = {j: 51840 // prod(map(order, LEV[j])) for j in V}
assert tuple(ORB[j] for j in sorted(V)) == (27,72,216,720,216,27)
COEFF = tuple(sum(ORB[j] * B[j-1][i] for j in ENDS) // 3 for i in range(6))
assert COEFF == (126,198,225,324,225,126)


def chain_lower(labels):
    if labels[0] and not any(labels[1:]):
        return 1 + (2**len(labels)-1)*(labels[0]-1)
    return {(0,1,0):4, (1,1,0):5}.get(labels,1)


def heights(d):
    a = tuple(sum(x*y for x,y in zip(row,d)) for row in B)
    q = 3 if any(x%3 for x in a) else 1
    return q, tuple(q*x//3 for x in a)


def bound(d):
    support = {i for i in V if d[i-1]}
    _,h = heights(d)
    def lower(U):
        if not (support & U):
            return 0
        return max(chain_lower(tuple(d[i-1] for i in path)) for path in paths(U))
    return tuple(ORB[j]*h[j-1]*prod(map(lower, LEV[j])) for j in sorted(V))


def enumerate_weights():
    for d in product(*(range(1080//x + 1) for x in COEFF)):
        if not any(d) or {i for i in V if d[i-1]} in [{j} for j in ENDS]:
            continue
        if sum(x*y for x,y in zip(d,COEFF)) <= 1080:
            yield d



def coarse(d):
    support = {i for i in V if d[i-1]}
    _,h = heights(d)
    return tuple(ORB[j]*h[j-1] * int(all(support & U for U in LEV[j])) for j in sorted(V))


def test_a3():
    """Check regular central angular inverses on projective letter coordinates."""
    from fractions import Fraction as F
    from itertools import permutations, combinations
    for labels,letters,n in [((0,1,0), (1,1,-1,-1), 4), ((1,1,0), (1,1,1,F(-8,5)), 5)]:
        equal = (1,1,1,1)
        # divide by one letter to represent projective tuples.
        lifts = {tuple(F(s,t[-1]) for s in t) for t in permutations(letters)} | {equal}
        assert len(lifts) == n == chain_lower(labels)
        for t in lifts:
            e1,e2,e3 = [sum(prod(u) for u in combinations(t,i)) for i in (1,2,3)]
            if labels[0] == 0:
                f = e2
                g = [e1-x for x in t]
                H = [[1-int(i==j) for j in range(4)] for i in range(4)]
            else:
                f = e1*e2-e3
                g = [e1**2-x**2 for x in t]
                H = [[2*e1-2*x*int(i==j) for j in range(4)] for i,x in enumerate(t)]
            d = 2+labels[0]
            assert f and all(4*x*y == d*f for x,y in zip(t,g))
            # Jacobian of angular map times f^2, on t_4 constant.
            a,b,c = [[f*(int(i==j)*t[i]*g[i]+t[i]*t[j]*H[i][j])
                      - t[i]*g[i]*t[j]*g[j] for j in range(3)] for i in range(3)]
            assert sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
                       for i in range(3))


def test_actual():
    """Two extra tests for the second smallest degree on the actual group."""
    from fractions import Fraction as F
    from itertools import combinations_with_replacement, permutations
    from collections import Counter

    # Log second moments on A4 e2. The two within-group eigenvalues and
    # axial derivative are checked in the proof. Check a complement directly.
    t = (1,1,1,-2,-2)
    assert len(set(permutations(t))) == 10
    assert all(x*(sum(t)-x) == -2 for x in t)
    assert sum(x*(sum(t)-x) for x in t)//2 == -5
    J = [[5*((-2 if i == j else t[i]*t[j])) + 4 for j in range(4)]
         for i in range(4)]
    assert sum((-1)**sum(x>y for i,x in enumerate(s) for y in s[i+1:]) *
               prod(J[i][j] for i,j in enumerate(s)) for s in permutations(range(4)))

    # Build s_(3,1) as h3*h1-h4 and compute moments at (1,1,1,x).
    w = Counter()
    for a in combinations_with_replacement(range(4),3):
        for i in range(4):
            w[tuple((a+(i,)).count(j) for j in range(4))] += 1
    for a in combinations_with_replacement(range(4),4):
        w[tuple(a.count(j) for j in range(4))] -= 1
    f = [sum(c for a,c in w.items() if a[3]==j) for j in range(5)]
    h = [sum(c*a[0]*(a[0]-a[1]) for a,c in w.items() if a[3]==j) for j in range(5)]
    assert f == [15,18,9,3,0] and h == [20,21,6,1,0]
    assert [(j-1)*c for j,c in enumerate(f)] == [-15,0,9,6,0]
    def rem(coeff):
        a,b = 0,0
        for c in reversed(coeff):
            a,b = c-F(5,2)*b,a-F(5,2)*b
        return a,b
    assert rem(f) == (F(45,4),F(27,4))
    assert rem(h) == (F(45,4),F(39,4))
    assert rem([(j-1)*c for j,c in enumerate(f)]) == (0,0)

    rows = [d for d in enumerate_weights()
            if heights(d)[0] == 3 and sum(x*y for x,y in zip(d,COEFF)) <= 918]
    small = [d for d in rows if sum(bound(d)) <= 2754]
    assert len(rows) == 186 and small == [(0,0,0,0,1,0),(0,0,0,0,1,2),
                                         (0,0,1,0,0,0),(2,0,1,0,0,0)]
    assert all(72*heights(d)[1][1]*(9 if sum(d)>1 else 11)>2754 for d in small)
    print('Actual-degree check passed. Non-end-ray singleton counts: 186, 4, 0.')


if __name__ == '__main__':
    test_a3()
    test_actual()
    candidates = list(enumerate_weights())
    by_q = [d for d in candidates if heights(d)[0] * sum(x*y for x,y in zip(d,COEFF)) <= 1080]
    survivors = [d for d in by_q if sum(coarse(d)) <= 1080]
    assert (len(candidates),len(by_q),len(survivors)) == (553,191,33)
    vals = sorted((sum(bound(d)),d) for d in candidates)
    assert vals[:2] == [(1296,(0,0,0,1,0,0)),(1431,(0,0,0,0,1,1))]
    print('A3 angular tests passed. Non-end-ray counts: 553, 191, 33, 0.')
    print('Surviving coarse labels, up to duality. Columns: d, q, coarse, chain bound.')
    for d in sorted(survivors):
        if d >= (d[5],d[1],d[4],d[3],d[2],d[0]):
            print(''.join(map(str,d)), heights(d)[0],sum(coarse(d)),sum(bound(d)))
