"""Exact limiting E6 central group proportions in the shifted 3-sublattice.

Use simplex edge cuts with exact barycentric weights. Optional --polyhedra
under Sage uses a separate rational polyhedron volume implementation.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import sys

from check_e6_height_rule import heights


def lin(a,b,u=1,v=1):
    return tuple(u*x+v*y for x,y in zip(a,b))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


# Rows evaluate heights at shifted labels 3*eta. Get the linear map by
# differences to allow basis evaluation at some zero coordinate values.
base = heights([2]*6)
forms = tuple(zip(*(lin(heights([2+3*(i==j) for j in range(6)]),base,1,-1)
                    for i in range(6))))


def profile(bits,sign):
    sample = tuple(x or 2 for x in bits)
    rows = [tuple(sign*z for z in r) for r in forms]
    value = lambda r:dot(r,sample)
    a = max(rows,key=value)
    even = [r for r in rows if value(r)%2==0]
    if len(even)==27:
        return 0,0,()
    if len(even)==15:
        lohi = [(Q(3,2),Q(2))]
        pool = even
        start,end = 0,1
    elif value(a)%2:
        return 1,1,()
    else:
        assert len(even)==11
        pool = [r for r in rows if r not in even]
        if sum(map(value,even)) == -4*value(a):
            lohi = [(Q(3,2),Q(17,10))]
            start,end = 1,0
        else:
            lohi = [(Q(2),Q(3)),(Q(9,2),Q(11,2)),(Q(17,2),Q(10))]
            start,end = 1,2
    c = max(pool,key=value)
    # This also directly checks chamberwise linearity of both extrema.
    assert all(min(lin(a,r,1,-1))>=0 for r in rows)
    assert all(min(lin(c,r,1,-1))>=0 for r in pool)
    d = lin(a,c,1,-1)
    events = []
    for lo,hi in lohi:
        for t,w in [(hi,1),(lo,-1)]:
            coeff = lin(d,a,t,-1)
            events.append((coeff,w))
    return start,end,tuple(events)


@lru_cache(None)
def simplex(values):
    # Vertex values of all remaining homogeneous half-space tests.
    for j,row in enumerate(values):
        if max(row)<=0 and min(row)<0:
            return Q(0)
        if min(row)>=0:
            return simplex(values[:j]+values[j+1:])
    if not values:
        return Q(1)
    a = values[0]
    i,k = a.index(max(a)), a.index(min(a))
    t = Q(a[i],a[i]-a[k])
    cut = [(1-t)*r[i]+t*r[k] for r in values]
    def side(h):
        return tuple(r[:h]+(z,)+r[h+1:] for r,z in zip(values,cut))
    return t*simplex(side(k))+(1-t)*simplex(side(i))


@lru_cache(None)
def poly(rows):
    from sage.all import Polyhedron, QQ
    # Compute projective simplex measure by coning to sum eta <= 1.
    ieqs = [[0]+[int(i==j) for j in range(6)] for i in range(6)]
    ieqs += [[1]+[-1]*6]+[[0]+list(r) for r in rows]
    p = Polyhedron(ieqs=ieqs, base_ring=QQ)
    return Q(str(p.volume(measure="ambient",engine="internal")*720))


def mass(rows):
    ans = simplex(rows)
    if "--polyhedra" in sys.argv:
        assert ans == poly(rows), rows
    return ans


def main():
    tally = Counter()
    for bits in product((0,1),repeat=6):
        a,b,u = profile(bits,1)
        c,d,v = profile(bits,-1)
        x = sum(w*mass((r,)) for r,w in u)
        y = sum(w*mass((s,)) for s,w in v)
        z = sum(w*t*mass((r,s)) for r,w in u for s,t in v)
        for ij,p in [((a,c),1-x-y+z),((b,c),x-z),((a,d),y-z),((b,d),z)]:
            assert 0<=p<=1
            tally[ij] += Q(p,64)
    assert sum(tally.values())==1
    assert all(tally[i,j]==tally[j,i] for i,j in list(tally))
    for ij,p in sorted(tally.items()):
        print(ij,p,float(p))
    f = sum(p for (i,j),p in tally.items() if i!=j)
    print("full rotations", f, float(f))
    print("distinct halfspace intersections checked",poly.cache_info().currsize)


if __name__=="__main__":
    main()

