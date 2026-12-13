"""Exact independent checks for E_TWO_LEAVES_SINGLE_FOLD.md.

Generate all roots from Cartan by reflections. Check the table against
individual roots and verify both discriminants from undivided derivatives.
No inference here about global components or the number of inverses.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
import sympy as S

from check_adjacent_active_single_fold import cartan, positive, solve, dot


rows = [
    (6, 1, 2, 'A', (1, 2), '3/2', '1/2', '4/3'),
    (6, 6, 2, 'A', (1, 2), '3/2', '1/2', '4/3'),
    (6, 1, 6, 'D', (), '1', '1/2', '2'),
    (7, 1, 2, 'A', (1, 2), '8/5', '4/7', '1'),
    (7, 2, 7, 'A', (3, 5), '5/9', '1', '7/3'),
    (7, 1, 7, 'D', (), '4/5', '2/3', '2'),
    (8, 1, 2, 'A', (1, 2), '5/3', '5/8', '4/5'),
    (8, 2, 8, 'A', (3, 6), '1/2', '3/2', '8/3'),
    (8, 1, 8, 'D', (), '2/3', '1', '2'),
]


def root_checks():
    seen = set()
    resonances = []
    for r, j, k, typ, powers, c, lo, hi in rows:
        C = cartan('E', r)
        leaves = [i for i, row in enumerate(C) if row.count(-1) == 1]
        J = [j-1, k-1]
        assert set(J) < set(leaves)
        assert (r, frozenset(J)) not in seen
        seen.add((r, frozenset(J)))
        I = [i for i in range(r) if i not in J]
        n = len(I) + (typ == 'A')
        cols = [solve(C, [int(i == h) for i in range(r)]) for h in J]
        assert sorted(x[J[0]]/x[J[1]] for x in cols) == [F(lo), F(hi)]
        roots = positive(C)
        G = [[x for x in roots if x[h] == x[J[0]] + x[J[1]] == 1]
             for h in J]
        assert [len(g) for g in G] == (
            [comb(n,p) for p in powers] if typ == 'A' else [2**(n-1), 2*n])
        # Use actual differences to check lattice generation.
        for g in G:
            for i in I:
                e = tuple(int(h == i) for h in range(r))
                assert any(tuple(a-b for a,b in zip(x,y)) == e
                           for x in g for y in g)
        # Covariance by pairing with EACH inactive simple coroot.
        c0 = None
        for i in I:
            for h in I:
                mus = [F(sum(dot(x,C[i])*dot(x,C[h]) for x in g), len(g))
                       for g in G]
                if i == h and c0 is None:
                    c0 = [v/2 for v in mus]
                assert mus == [v*C[i][h] for v in c0]
        assert c0[1]/c0[0] == F(c)
        if F(lo)**2 <= F(c) <= F(hi)**2:
            assert F(lo)**2 < F(c) < F(hi)**2
            resonances.append((r,j,k))
        # Enumerate possible axes by deleting inactive nodes in turn.
        axes = []
        for i in I:
            if sum(C[i][h] == -1 for h in I) != 1:
                continue
            dist = []
            for g in G:
                mean = F(sum(x[i] for x in g), len(g))
                hist = Counter(x[i]-mean for x in g)
                dist.append({x:F(v,len(g)) for x,v in hist.items()})
            if typ == 'D':
                if dist == [{-F(1,2):F(1,2), F(1,2):F(1,2)},
                            {-1:F(1,2*n), 1:F(1,2*n), 0:F(n-1,n)}]:
                    axes.append(i)
            else:
                p = [F(h,n) for h in powers]
                assert p[0]+p[1] != 1
                if dist == [{-v:1-v,1-v:v} for v in p]:
                    axes.append(i)
        assert axes, (r,j,k)
        print(f'E{r} nodes {j},{k}: axis {axes[0]+1}, covariance {c0}')
    assert len(seen) == 9
    assert resonances == [(6,1,2),(6,6,2),(6,1,6),(7,1,7)]


def algebra_checks():
    a,b,u,s,p,q,l = S.symbols('a b u s p q l')
    def D(f):
        return s*S.diff(f,s)
    def disc(M):
        M1,M2 = M
        N1,N2 = [S.cancel(D(x)) for x in M]
        eq = (a*a+b*b*u)*(u*N1+N2) + u*(a*M1+b*M2)**2
        return S.discriminant(eq,u)
    P = [1-v+v*s for v in (p,q)]
    M = [D(x)/x-v for v,x in zip((p,q),P)]
    d,e = p*(1-p), q*(1-q)
    T = (a*p+b*q)**2*(1-p)*(1-q)
    T += ((a*a*d+b*b*e)*(p*q+(1-p)*(1-q))-4*a*b*d*e)*s
    T += (a*(1-p)+b*(1-q))**2*p*q*s**2
    assert S.cancel(disc(M)*(P[0]*P[1])**2-T*T+4*a*a*b*b*d*e*s*s)==0
    X = s+1/s
    M = [D(1+s)/(1+s)-S.Rational(1,2),D(X)/(X+2*l)]
    T = (a*a/4+b*b+a*b)*X+l*a*a/2-2*a*b
    assert S.cancel(disc(M)*(X+2*l)**2 - T*T +
                    8*a*a*b*b*(l*X+2)/(X+2))==0
    print('Both axial discriminants verified symbolically')


def last_e8():
    C = cartan('E', 8)
    J, L, R = [4,7], [0,2,3,1], [5,6]
    block = [[solve(C,[int(i==k) for i in range(8)])[j]
              for k in J] for j in J]
    assert block == [[20,5],[5,2]]
    roots = positive(C)
    pairs = []
    for j in J:
        g = [x for x in roots if x[j]==1 and sum(x[h] for h in J)==1]
        S0 = {tuple(x[i] for i in L) for x in g}
        S1 = {tuple(x[i] for i in R) for x in g}
        assert len(S0)*len(S1)==len(g)
        for group in [S0,S1]:
            for i in range(len(next(iter(group)))):
                if len(group)>1:
                    e = tuple(int(k==i) for k in range(len(next(iter(group)))))
                    assert any(tuple(x-y for x,y in zip(v,w))==e
                               for v in group for w in group)
        pairs.append((S0,S1))
    assert [len(x[0]) for x in pairs]==[10,1]
    assert pairs[0][1]=={(0,0),(1,0),(1,1)}
    assert pairs[1][1]=={(0,0),(0,1),(1,1)}
    print('E8 nodes 5,8: product orbits and inverse Cartan checked')


if __name__ == '__main__':
    last_e8()
    root_checks()
    algebra_checks()

