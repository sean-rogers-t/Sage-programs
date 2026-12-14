"""Exact E6 orbit, plane and marking checks, standard Python 3."""
from fractions import Fraction
from collections import Counter
from itertools import combinations

# Dynkin labels. Reconstruct the weight pairing by Gaussian elimination.
C = [[2 if i == j else -int(''.join(sorted((str(i+1), str(j+1))))
     in ('13','24','34','45','56')) for j in range(6)] for i in range(6)]
A = [[Fraction(x) for x in row]+[Fraction(i == j) for j in range(6)]
     for i,row in enumerate(C)]
for i in range(6):
    A[i] = [a/A[i][i] for a in A[i]]
    for j in range(6):
        if i != j:
            A[j] = [x-A[j][i]*y for x,y in zip(A[j], A[i])]
inv = [a[6:] for a in A]


def scalar(x, y):
    return sum(x[i]*inv[i][j]*y[j] for i in range(6) for j in range(6))


def sub(x, y):
    return tuple(a-b for a,b in zip(x, y))


def neg(x):
    return tuple(-i for i in x)


def refl(x, i):
    return tuple(a-x[i]*b for a,b in zip(x, C[i]))


def orbit(x, nodes=range(6)):
    seen, todo = {x}, [x]
    for u in todo:
        for i in nodes:
            v = refl(u, i)
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return seen


def rootsign(r):
    return 1 if scalar(r,(1,)*6) > 0 else -1


def check():
    w = (1,0,0,0,0,0)
    weights = orbit(w)
    roots = orbit(tuple(C[0]))
    assert len(weights) == 27 and len(roots) == 72
    rem, sizes = set(weights), []
    while rem:
        o = orbit(next(iter(rem)), range(1,6))
        sizes.append(len(o))
        rem -= o
    assert sorted(sizes) == [1,10,16]
    assert Counter(scalar(x,w) for x in weights) == {
        Fraction(4,3):1, Fraction(1,3):16, Fraction(-2,3):10}
    assert sum(x[0] == 1 for x in weights) == 6
    assert sum(scalar(w,r)==1 for r in roots) == 16
    assert Counter(scalar(v,v) for x,y in combinations(weights,2)
                   for v in [sub(x,y)]) == {2:216, 4:135}
    assert 1 + (72*6-2*27)//2 == 190
    assert (27-1)*(27-2)//2-135 == 190
    # No third minuscule hyperplane contains the flat of a pair
    # differing by a root. This uses a Gram determinant check.
    x, y = w, refl(w, 0)
    b = scalar(x,y)
    a = scalar(w,w)
    for z in weights-{x,y}:
        c, d = scalar(z,x), scalar(z,y)
        assert a**3+2*b*c*d-a*(b*b+c*c+d*d) > 0
    print("minuscule marking", sorted(sizes), "genus", 190, "ordinary nodes", 135)
    # The D4 subsystem on 2345. Orbit-stabilize this set of 24
    # signed roots, retaining the sign of the product of all
    # positive roots outside the subsystem. This checks the
    # character of the relative product on its full normalizer.
    subroots = frozenset(orbit(tuple(C[1]), range(1,5)))
    assert len(subroots) == 24
    lines = {r for r in roots if rootsign(r) > 0}
    complements = {subroots:1}
    todo = [subroots]
    for R in todo:
        for i in range(6):
            RR = frozenset(refl(r,i) for r in R)
            s = complements[R]*(-1 if tuple(C[i]) not in R else 1)
            if RR not in complements:
                todo.append(RR)
                complements[RR] = s
            assert complements[RR] == s
    assert len(complements) == 45
    assert 51840//len(complements) == 192*6
    assert all(len(R & lines) == 12 for R in complements)
    print("D4 conjugates and normalizer", len(complements), 192*6)
    # Verify largest possible root counts from simply laced
    # factors, and determinant obstruction at full rank.
    simple = [('A'+str(i),i,i*(i+1)//2,i+1) for i in range(1,7)]
    simple += [('D'+str(i),i,i*(i-1),4) for i in range(4,7)]
    def types(k=0,rank=0,n=0,det=1,names=()):
        if n >= 12 and (rank < 6 or any(det == 3*x*x for x in range(1,10))):
            yield n,names
        for i in range(k,len(simple)):
            name,r,q,d = simple[i]
            if rank+r <= 6:
                yield from types(i,rank+r,n+q,det*d,names+(name,))
    # D4 fills its parabolic closure and has no perpendicular root.
    assert not any(r[1:5] == (0,0,0,0) for r in roots)
    large = sorted((n,L) for n,L in types() if 'D4' not in L or len(L)==1)
    assert large == [(12,('D4',)), (15,('A5',)), (16,('A1','A5')), (20,('D5',))]
    print("large root systems", large)


if __name__ == '__main__':
    check()
