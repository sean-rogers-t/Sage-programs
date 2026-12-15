"""Exact fixed-rank checks for E6_STRETCH_TOTALS.md. Python with SymPy."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import prod
import sympy as s
from sympy.matrices.normalforms import smith_normal_form


def e6():
    A=2*s.eye(6)
    edges=((0,2),(1,3),(2,3),(3,4),(4,5))
    for i,j in edges:
        A[i,j]=A[j,i]=-1
    B=A.inv()
    assert A.det()==3
    assert [i+1 for i in range(6) if any(x.q==3 for x in B.row(i))]==[1,3,5,6]
    assert all(x.q==1 for x in B*s.ones(6,1))
    # Cartan matrices after deletion, in ordered chains followed by the spin ends.
    data = [((5,4,3,1,2),[5]),((0,2,3,4,5),[5]),((0,5,4,3,1),[1,4]),
            ((0,2,1,4,5),[2,1,2]),((5,0,2,3,1),[1,4]),((0,2,3,1,4),[5])]
    for i,(nodes,sizes) in enumerate(data):
        C=A.extract(nodes,nodes)
        M=2*s.eye(5)
        for j in range(4):
            if j+1 in [sum(sizes[:k]) for k in range(1,len(sizes))]:
                continue
            h=2 if i in (0,5) and j==3 else j
            M[h,j+1]=M[j+1,h]=-1
        assert C==M
    print("E6 center and all six retained diagrams passed.")


def torsion():
    # Use vector coordinates for D5. The saturation quotient inside its root
    # lattice embeds in the saturation quotient inside Z^5. It is enough to
    # bound the exponent there. A maximal independent subset spans the same
    # rational subspace as a given subset, so it suffices to use <=5 rows.
    roots=[tuple(int(k==i)+a*int(k==j) for k in range(5))
           for i,j in combinations(range(5),2) for a in (-1,1)]
    n=0
    for d in range(1,6):
        for S in combinations(roots,d):
            J=smith_normal_form(s.Matrix(S),domain=s.ZZ)
            assert all(abs(J[i,i])<=2 for i in range(d))
            n+=1
    print("D5 saturation exponent bound across",n,"root subsets passed.")


def sizes(n,m=1):
    if n==0:
        yield ()
    for i in range(m,n+1):
        for rest in sizes(n-i,i):
            yield (i,)+rest


def add_poly(letters):
    f = Counter()
    for terms in combinations_with_replacement(letters,3):
        v = tuple(map(sum,zip(*(w for w,c in terms))))
        f[v]+=prod(c for w,c in terms)
    return f


def flats():
    checked=0
    for n in range(1,6):
        for blocks in sizes(n):
            d=len(blocks)
            u=(0,)*d
            free=[(tuple(a*int(j==i) for j in range(d)),1)
                  for i,b in enumerate(blocks) for _ in range(b) for a in (-1,1)]
            for p in range(6-n):
                letters=free+[(u,1)]*(2*p)+[(u,-1)]*(2*(5-n-p))
                f=add_poly(letters)
                for w,c in letters:
                    f[w]-=c
                assert all(sum(map(abs,w))<=3 for w,c in f.items() if c)
                for h in product((-1,0,1),repeat=d):
                    if h==u:
                        continue
                    dot=lambda w: sum(x*y for x,y in zip(h,w))
                    face={w:c for w,c in f.items() if c and dot(w)==3}
                    assert face==add_poly([(w,c) for w,c in free if dot(w)==1])
                checked+=1
    print("D5 vector cubic on",checked,"free-block and pin profiles passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    e6()
    torsion()
    flats()
