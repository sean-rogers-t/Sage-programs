"""Exact checks for F4_TORUS_LIFTS.md. Python 3.8+ stdlib."""

from functools import reduce
from itertools import combinations, permutations
from math import gcd


# Coroot rows. Generate the root set under the four reflections.
C = ((2,-1,0,0), (-1,2,-1,0), (0,-2,2,-1), (0,0,-1,2))
inds = range(4)
I = tuple(tuple(int(i == j) for j in inds) for i in inds)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def det(A):
    val = 0
    for p in permutations(inds):
        u = 1
        for i in inds:
            u *= A[i][p[i]] * (-1)**sum(p[j] > p[i] for j in range(i))
        val += u
    return val


def refl(x,j):
    return tuple(x[k] - I[k][j]*dot(C[j],x) for k in inds)


def orbit(x):
    out = {x}
    todo = [x]
    while todo:
        u = todo.pop()
        for j in inds:
            v = refl(u,j)
            if v not in out:
                out.add(v)
                todo.append(v)
    return out


def check(s,c):
    active = [int(a)-1 for a in s]
    layer = [v for v in roots if sum(v[i] for i in active) == 1]
    # Cauchy-Binet coefficient at every candidate triple is a square in
    # active labels. Check all minimal triples with any nonzero polynomial.
    triples = {}
    for row in combinations(layer,3):
        coeff = tuple(det((weights[i],)+row) for i in active)
        if not any(coeff):
            continue
        defect = tuple(map(sum,zip(*row)))
        triples.setdefault(dot(c,defect),[]).append((defect,coeff))
    top = triples[min(triples)]
    assert all(min(q) > 0 or max(q) < 0 for _,q in top)
    if s in ('1','4'):
        ((u,_),) = top
        j = 3 if s == '1' else 0
        assert dot(C[j],u) == -1
        delta = I[j]
    else:
        (u,_),(v,_) = top
        delta = tuple(x-y for x,y in zip(u,v))
    assert reduce(gcd,delta) == 1
    # A separate proof of the mod-p orbit rank >=2 in each application.
    # Rank would drop iff p divided all 2-row minors. Delta is primitive,
    # so minors against its own Weyl translates already suffice.
    O = orbit(delta)
    assert reduce(gcd,(delta[i]*a[j]-delta[j]*a[i]
                       for a in O for i,j in combinations(inds,2))) == 1
    return len(triples[min(triples)])


assert det(C) == 1
weights = tuple(tuple(det(tuple(I[k] if t == i else C[t] for t in inds))
                      for k in inds) for i in inds)
assert tuple(tuple(dot(C[j],w) for j in inds) for w in weights) == I
roots = orbit(I[0]) | orbit(I[3])
assert len(roots) == 48
table = {'1':'1111','2':'2111','12':'3111','13':'1221','14':'1111',
         '23':'1111','123':'2111','124':'1211','1234':'2112'}
table.update({''.join(str(5-int(v)) for v in s[::-1]):c[::-1] for s,c in table.items()})
assert len(table) == 15
assert sum(check(s,tuple(map(int,c))) for s,c in table.items()) == 28
print("F4 torus lifts: 48 roots, 15 supports, 28 optimal triples, "
      "all 15 primitive differences have orbit rank >=2 modulo every prime")
