"""Exact root and Laurent checks for the E6 sign-orbit estimate."""
from itertools import combinations, product
from math import gcd

EDGES = ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3))
NEIGH = [set() for _ in range(6)]
for a, b in EDGES:
    NEIGH[a].add(b)
    NEIGH[b].add(a)


def orbit(v):
    seen = {v}
    todo = [v]
    for a in todo:
        for i, c in enumerate(a):
            if not c:
                continue
            z = list(a)
            z[i] = -c
            for j in NEIGH[i]:
                z[j] += c
            t = tuple(z)
            if t not in seen:
                seen.add(t)
                todo.append(t)
    return len(seen), len({min(x, tuple(-t for t in x)) for x in seen})


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def root_check():
    basis = [tuple(int(j == i) for j in range(6)) for i in range(6)]
    cartan = [tuple(2*int(i == j)-int(j in NEIGH[i]) for j in range(6))
              for i in range(6)]
    r1 = (4, 3, 5, 6, 4, 2)
    r2 = (3, 6, 6, 9, 6, 3)
    r6 = (2, 3, 4, 6, 5, 4)
    for i, v in [(0, r1), (1, r2), (5, r6)]:
        assert [dot(row, v) for row in cartan] == [3*t for t in basis[i]]
    sizes = [orbit(e) for e in basis]
    assert sizes == [(27, 27), (72, 36), (216, 216), (720, 360),
                     (216, 216), (27, 27)]
    assert min(orbit(tuple(a+b for a, b in zip(*pair)))[1]
               for pair in combinations(basis, 2)) >= 27
    assert orbit((4, 0, 0, 0, 0, -5)) == (270, 270)
    assert orbit((5, 0, 0, 0, 0, -4)) == (270, 270)
    ex = set()
    for d in product(range(3), repeat=6):
        if any(d[1:5]) and dot(d, [x+y for x, y in zip(r1, r6)]) < 12:
            ex.add(d)
    assert ex == {basis[i] for i in [1, 2, 4]}
    for d in range(1, 12):
        for e in range(12):
            w = (d, 0, 0, 0, 0, e)
            h = dot(w, r2)+dot(w, r6)
            assert h == 5*d+7*e and h//gcd(h, 3) >= 4
    print("E6 vector/projective ray sizes", sizes)


def vector_facet():
    # Each surviving permutation of the six-row determinant is
    # the identity or a swap involving row zero. Independent
    # enumeration of the left side, before using t^2-u^2=4.
    cols = {}
    for j in range(5):
        for signs in product((-1, 1), repeat=6):
            v = list(signs[1:])
            v[j] += signs[0]
            key = tuple(v)
            cols[key] = cols.get(key, 0)+1-signs[0]*signs[1+j]
    lhs = {k: v for k, v in cols.items() if v}
    rhs = {tuple(x): 4 for x in product((-1, 0, 1), repeat=5)
           if x.count(0) == 1}
    assert lhs == rhs and len(lhs) == 80
    maximum = max(dot(v, (5, 5, 3, 2, 1)) for v in lhs)
    assert [v for v in lhs if dot(v, (5, 5, 3, 2, 1)) == maximum] == [
        (1, 1, 1, 1, 0)]
    print("D5 vector facet", len(lhs), "exponents, unique vector-wall extremum")


if __name__ == "__main__":
    root_check()
    vector_facet()
