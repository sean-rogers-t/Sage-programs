"""Exact independent checks for F4_ORDERED_GENUS and F4_PATH_GENUS."""

from itertools import combinations, product
from math import comb
import sympy as s


def group_bounds():
    for N in (24, 48, 72, 96, 120, 384, 1128, 4992):
        for r in range(3,N-1):
            # This formula avoids constructing very large binomial coefficients.
            q=min(3,r,N-r)
            assert comb(N,q)>=2*N*(N//r)
        assert 2*(comb(N,2)-comb(N-2,2)-1)==4*(N-2)
        # Compare the coefficients of the branch degree.
        assert N*(N-2)>4*(N-1)
        assert 4*(N-2)>2*(N-1)
    for N,D,P,g,h in [(384,1536,192,481,767),(4992,21696,1536,7585,10847),
                       (1128,4872,528,1609,2435),(96,384,96,97,191)]:
        assert 2*g-2==D-N-P and 2*h-2==D-4
        assert g%12==1 and h%6==5
    print("Clique inequalities and all four Riemann-Hurwitz rows passed")


def signed_roots():
    A=[list(v) for v in product((-1,1),repeat=4)]
    for i in range(4):
        for a in (-2,2):
            v=[0]*4
            v[i]=a
            A.append(v)
    B=[]
    for i,j in combinations(range(4),2):
        for a,b in product((-2,2),repeat=2):
            v=[0]*4
            v[i]=a
            v[j]=b
            B.append(v)
    return list(map(tuple,A)), list(map(tuple,B))


def reflection_test():
    short,long=signed_roots()
    roots=short+long
    pos=[v for v in roots if v>tuple(-i for i in v)]
    assert len(pos)==24
    def refl(v,a):
        d=sum(i*i for i in a)
        n=2*sum(i*j for i,j in zip(v,a))
        assert n%d==0
        return tuple(i-n//d*j for i,j in zip(v,a))
    perms=[tuple(roots.index(refl(v,a)) for v in roots) for a in pos]
    one=tuple(range(48))
    def order(gens):
        S={one}
        todo=[one]
        while todo:
            g=todo.pop()
            for r in gens:
                h=tuple(g[i] for i in r)
                if h not in S:
                    S.add(h)
                    todo.append(h)
        return len(S)
    assert order(perms)==1152
    # Enumerate all subsets of reflection lines closed under conjugating
    # by included reflections. Every intersection with a subgroup occurs.
    def idx(v):
        return pos.index(max(v,tuple(-i for i in v)))
    table=[[idx(refl(v,a)) for v in pos] for a in pos]
    def close(S):
        while True:
            T=S|{table[i][j] for i in S for j in S}
            if T==S:
                return frozenset(S)
            S=T
    seen={frozenset()}
    todo=list(seen)
    while todo:
        S=todo.pop()
        for i in set(range(24))-S:
            T=close(S|{i})
            if T not in seen:
                seen.add(T)
                todo.append(T)
    assert max(len(S) for S in seen if len(S)<24)==16
    best=[S for S in seen if len(S)==16]
    assert len(best)==6
    assert sorted((len(S&set(range(12))),len(S-set(range(12)))) for S in best)==[(4,12)]*3+[(12,4)]*3
    for S in best:
        assert order([perms[i] for i in S])==384
    print(len(seen),"reflection-closed subsets, six order-384 maximizers")


def projection_volumes():
    # Rebuild both 3D projected hulls from the 24 short weights.
    # Avoid the shadow formula used in the proof. Project by a simple
    # root after converting doubled Euclidean coordinates to root letters.
    from sage.all import Polyhedron, ZZ
    A,B=signed_roots()
    simple=s.Matrix([[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]])
    uv=[s.Matrix([v])*simple.inv() for v in A]
    assert all(x.is_integer for v in uv for x in v)
    results=[]
    for i in (0,2):
        pts=[tuple(int(v[j]) for j in range(4) if j!=i) for v in uv]
        P=Polyhedron(vertices=pts,base_ring=ZZ)
        assert P.dim()==3 and P.interior_contains([0,0,0])
        # Cone on each facet. Exact determinant triangulation from a vertex.
        total=0
        for face in P.faces(2):
            vs=face.vertices()
            start=vs[0]
            for edge in P.faces(1):
                a,b=edge.vertices()
                if a in vs and b in vs and start!=a and start!=b:
                    total+=abs(s.Matrix([list(t) for t in (start,a,b)]).det())
        results.append(int(total))
    assert results==[40,24],results
    assert (96-results[0])//2==28 and (96-results[1])//2==36
    assert 2*865-2==384+24*(28+36)-2*96
    print("Projected normalized volumes by exact triangulation:",results)


if __name__=="__main__":
    group_bounds()
    reflection_test()
    projection_volumes()
