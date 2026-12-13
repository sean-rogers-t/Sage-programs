"""Small exact check of rationality of the cubic determinant parameter on E6."""
from itertools import combinations, permutations
from math import prod


def det(M):
    return sum((-1)**sum(p[i]>p[j] for i,j in combinations(range(6),2))
               *prod(row[j] for row,j in zip(M,p)) for p in permutations(range(6)))


def orbit():
    # Three times the projections in the cubic surface coordinates.
    one = [1]*6
    e = [[3*int(i==j) for j in range(6)] for i in range(6)]
    return ([[-z for z in a] for a in e]+
            [[x+y-1 for x,y in zip(a,b)] for a,b in combinations(e,2)]+
            [[x-y for x,y in zip(one,a)] for a in e])


def values(v):
    w = orbit()
    a = [sum(x*y for x,y in zip(r,v)) for r in w]
    assert len(set(map(tuple,w))) == len(a) == 27
    def moment(k):
        return [sum(k*t**(k-1)*c for t,c in zip(a,col)) for col in zip(*w)]
    m = [moment(k) for k in (2,5,6,8,9)]
    delta = [sum(c*prod(a[:i]+a[i+1:]) for i,c in enumerate(col)) for col in zip(*w)]
    return det(m+[moment(12)]), det(m+[delta])


if __name__=="__main__":
    v = [1,3,7,12,18,29]
    d,e = values(v)
    assert d*e
    print("two exact integer Jacobians nonzero, residues mod 101",d%101,e%101)
    # Independent structural check. The ratio has degree 15. Vary t along
    # the line of a single reflection in cubic surface coordinates and
    # check both alternating determinants change sign under the reflection.
    # Swapping neighboring y's generates the A5. Reflection in h-e1-e2-e3
    # adds x-y1-y2-y3 to each of the first three y's.
    v = [3*a for a in v]
    j = values(v)
    for i in range(5):
        a=v.copy()
        a[i],a[i+1]=a[i+1],a[i]
        assert values(a)==tuple(-z for z in j)
    c = sum(v)//3-sum(v[:3])
    assert values([x+c if i<3 else x for i,x in enumerate(v)])==tuple(-z for z in j)

