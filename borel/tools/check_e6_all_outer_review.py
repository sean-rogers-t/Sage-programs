"""Independent reconstruction of the E6 grade-one and grade-two rows.

Enumerate every ordinary mixed support, form the roots as a single
reflection orbit, and compare the angular weights to type A branching
via interlacing partitions. No project character code is used.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product


nodes = set(range(6))
cartan = ((2, 0, -1, 0, 0, 0),
          (0, 2, 0, -1, 0, 0),
          (-1, 0, 2, -1, 0, 0),
          (0, -1, -1, 2, -1, 0),
          (0, 0, 0, -1, 2, -1),
          (0, 0, 0, 0, -1, 2))
neighbors = [{j for j, c in enumerate(row) if c < 0} for row in cartan]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def roots():
    start = (0, 0, 0, 0, 0, 1)
    rr = {start}
    q = [start]
    while q:
        v = q.pop()
        for i in sorted(nodes):
            u = list(v)
            u[i] -= dot(v, cartan[i])
            w = tuple(u)
            if w not in rr:
                rr.add(w)
                q.append(w)
    assert len(rr) == 72
    return [v for v in rr if min(v) >= 0]


positive = roots()


def components(T):
    T = set(T)
    while T:
        a = T.pop()
        sub = {a}
        queue = [a]
        while queue:
            b = queue.pop()
            new = T & neighbors[b]
            queue.extend(new)
            sub |= new
            T -= new
        yield sub


def mixed(S):
    # Count vertex edges by cost one roots on active nodes.
    return sum(sum(v[j] for j in S) == 1 for v in positive) > 6


def order(T):
    # The angular component is a type A chain.
    ends = [i for i in T if len(T & neighbors[i]) <= 1]
    result = [min(ends)]
    while len(result) < len(T):
        i, = (neighbors[result[-1]] & T) - set(result)
        result.append(i)
    return tuple(result)


@lru_cache(None)
def interlace(lam):
    if len(lam) == 1:
        return ((lam[0],),)
    ranges = [range(b, a+1) for a, b in zip(lam, lam[1:])]
    return tuple((sum(lam)-sum(mu),) + wt
                 for mu in product(*ranges) for wt in interlace(mu))


def module(chains, labels):
    def chain(C):
        lam = tuple(sum(labels[j] for j in C[k:]) for k in range(len(C)+1))
        for v in interlace(lam):
            yield tuple(a-b for a, b in zip(v, v[1:]))

    return Counter(sum(weights, ()) for weights in product(*map(chain, chains)))


def tensor(v, w):
    return Counter(tuple(a+b for a, b in zip(x, y))
                   for x, y in product(v.elements(), w.elements()))


def square(v, sym):
    pairs = combinations_with_replacement if sym else combinations
    return Counter(tuple(a+b for a, b in zip(x, y))
                   for x, y in pairs(v.elements(), 2))


def check(S, i, collisions):
    I = neighbors[i] - S
    J = S - {i}
    R = nodes - I - S
    chains = tuple(map(order, components(R)))
    angular = sum(chains, ())

    def grade(t):
        return Counter((u[i], tuple(-dot(u, cartan[k]) for k in angular))
                       for u in positive
                       if all(u[j] == t.get(j, 0) for j in I | J))

    def times(f, xs):
        return Counter((x, v) for x, v in product(xs, f.elements()))

    P = {}
    kk = {}
    private = set()
    for b in sorted(I | J):
        nu = [-c for c in cartan[b]]
        P[b] = module(chains, nu)
        assert grade({b: 1}) == times(P[b], [0, 1] if b in neighbors[i] else [0])
        if b in J:
            continue
        twice = [2*c for c in nu]
        Q = module(chains, twice)
        exterior = Counter()
        for k in neighbors[b] & R:
            exterior.update(module(chains, [a-c for a, c in zip(twice, cartan[k])]))
        assert exterior == square(P[b], False)
        complement = square(P[b], True)
        complement.subtract(Q)
        assert min(complement.values(), default=0) >= 0
        assert grade({b: 2}) == times(+complement, [1])
        kk[b] = F(4*sum(Q.values()), sum(P[b].values())**2)
        for C in chains:
            if not (set(C) & neighbors[b]):
                continue
            if any(neighbors[k] & J for k in C):
                continue
            assert len(C) <= 2
            assert b in neighbors[C[0]] | neighbors[C[-1]]
            mark = (b, len(C)+1)
            assert mark not in private
            private.add(mark)

    for b, l in combinations(I, 2):
        assert grade({b: 1, l: 1}) == times(tensor(P[b], P[l]), [1])
    if I:
        mass = sum(1/k for k in kk.values())
        assert mass <= F(5, 6)
        angular_max = F(0)
        for b, N in private:
            r = kk[b] * F(N+2, 2*(N+1))
            angular_max = max(angular_max, mass+1/r-1/kk[b])
            if len(I) == 1 and kk[b]-r < 1:
                c = kk[b]-r
                d = 2*c/(1-c)
                assert d.denominator == 1 and d >= 3 and r > c > 0
                label = ''.join(str(j+1) for j in sorted(S))
                collisions.add((label, i+1, N, int(d)))
        assert angular_max <= 1
        return 1, len(private), mass, angular_max
    if len(J) == 1:
        assert (i, next(iter(J))) in [(0, 2), (5, 4), (1, 3)]
    return 0, 0, F(0), F(0)


if __name__ == "__main__":
    supports = [set(t) for k in range(2, 7)
                for t in combinations(sorted(nodes), k) if mixed(t)]
    assert len(supports) == 45
    collisions = set()
    rows = [check(S, i, collisions) for S in supports for i in sorted(S)]
    assert collisions == {
        ('13', 3, 2, 4), ('56', 5, 2, 4), ('13', 3, 3, 6), ('56', 5, 3, 6),
        ('12', 2, 3, 6), ('26', 2, 3, 6), ('136', 3, 2, 6), ('156', 5, 2, 6)
    }
    print("one-mass collisions", len(collisions))
    a, b, u, v = zip(*rows)
    print("mixed supports, edges, active edges with inactive neighbors, private components",
          len(supports), len(rows), sum(a), sum(b))
    print("maxima", max(u), max(v))
