"""Independent arithmetic for LOW_GENUS_INVERSE_AUDIT and WEYL_SECOND_ZERO.

Ordinary Python, no Sage, subgroup lists or numerical inference. Tests
root data, ordered pairs, E8 frame, Fourier count and genus inequalities.
The branch, valuation and group arguments are mathematical proofs.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def orbit(x, generators):
    seen, todo = {x}, [x]
    while todo:
        v = todo.pop()
        for g in generators:
            y = g(v)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


def dot(v,w):
    return sum(x*y for x,y in zip(v,w))


def root_pairs(r):
    links = [(0,2),(1,3)]+[(j,j+1) for j in range(2,r-1)]
    C = [[2*int(i==j) for i in range(r)] for j in range(r)]
    for i,j in links:
        C[i][j] = C[j][i] = -1
    rho = {6:[16,22,30,42,30,16],7:[34,49,66,96,75,52,27],
           8:[92,136,182,270,220,168,114,58]}[r]
    assert all(dot(row,rho)==2 for row in C)
    assert sum(rho)>=156 and rho[3]>=42
    e = [(0,)*i+(1,)+(0,)*(r-1-i) for i in range(r)]
    def reflection(i,v):
        x = v[:i]+(v[i]-dot(C[i],v),)+v[i+1:]
        return max(x,tuple(-z for z in x))
    roots = orbit(e[0],[lambda v,i=i:reflection(i,v) for i in range(r)])
    assert len(roots)=={6:36,7:63,8:120}[r]
    refl = [lambda vw,i=i:(reflection(i,vw[0]),reflection(i,vw[1]))
            for i in range(r)]
    adj = orbit((e[0],e[2]),refl)
    perp = orbit((e[0],e[1]),refl)
    assert not adj.intersection(perp)
    assert len(adj)+len(perp)==len(roots)*(len(roots)-1)
    assert prod(range(1,6,2))<len(roots)
    d = 8 if r<8 else 56
    assert 1+F(d*(r-4),4)>{6:4,7:6,8:49}[r]
    print('E'+str(r),'ordered pair orbit counts',
          len(roots),len(adj),len(perp),'minimum odd value bound',F(sum(rho),2))


def frame_test():
    # Integer coordinates twice the standard Euclidean coordinates.
    R = {x for x in product((-1,1),repeat=8) if prod(x)==1}
    E = [tuple(2*int(i==j) for i in range(8)) for j in range(8)]
    for a,b in combinations(E,2):
        for s,t in product((-1,1),repeat=2):
            R.add(tuple(s*x+t*y for x,y in zip(a,b)))
    assert len(R)==240
    # Frame axis 2*i+j corresponds to (two bits of i, j).
    basis = [tuple(x+(-1)**j*y for x,y in zip(E[2*i],E[2*i+1]))
             for i in range(4) for j in range(2)]
    planes = {frozenset(x for x in range(8) if bin(x&a).count('1')%2==b)
              for a in range(1,8) for b in (0,1)}
    assert len(planes)==14
    assert all(len(x&y)%2==0 for x in planes for y in planes)
    alt = {tuple(t*x for x in v) for t in (-1,1) for v in basis}
    for P in planes:
        for s in product((-1,1),repeat=4):
            alt.add(tuple(sum(c*basis[i][j] for c,i in zip(s,P))//2
                          for j in range(8)))
    assert alt==R
    # All affine maps with independent columns as permutations of bitsets.
    maps = []
    for a,b,c in product(range(1,8),repeat=3):
        p = [0,a,b,a^b,c,a^c,b^c,a^b^c]
        if len(set(p))<8:
            continue
        maps.extend(tuple(x^d for x in p) for d in range(8))
    assert len(maps)==1344
    assert len({(p[0],p[1]) for p in maps})==56
    todo = set(frozenset(x) for x in combinations(range(8),4))
    lens = []
    while todo:
        chosen = next(iter(todo))
        O = {frozenset(p[i] for i in chosen) for p in maps}
        lens.append(len(O))
        assert O==planes or planes.isdisjoint(O)
        todo-=O
    assert sorted(lens)==[14,56]
    # Low-dimensional possible character counts surviving trace zero,
    # plane-kernel exclusion and orbit stabilizer inequalities.
    survivors = []
    for n0,n2,n4,n6,n8 in product(range(1,56),(0,28),range(0,56,14),
                                   (0,28),range(56)):
        if n0+n2+n4+n6+n8>=56:
            continue
        if not n2+n6 or 2*n0+n2!=n6+2*n8 or n8>n0:
            continue
        if n6 and n2==n4==0 and n0<n8+n6:
            continue
        survivors.append((n0,n2,n4,n6,n8))
    assert not survivors
    print('E8 frame, affine planes and character bounds verified')


if __name__=='__main__':
    for rank in (6,7,8):
        root_pairs(rank)
    frame_test()

