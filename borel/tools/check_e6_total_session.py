"""Checks for E6_TOTAL_SESSION.md (ordinary Python 3.9+, no packages)."""
from collections import Counter
from itertools import combinations, product
from math import prod


def exps(n,d):
    if n == 1:
        yield (d,)
        return
    for a in range(d+1):
        for z in exps(n-1,d-a):
            yield (a,)+z


def mac(draw,p=1009):
    """Projective Jacobian smoothness by Macaulay rank mod p."""
    n = max(draw)+1
    f = Counter()
    for e in exps(len(draw),6):
        g = tuple(sum(a for i,a in zip(draw,e) if i==j) for j in range(n))
        # h1*h5 - h6 has coefficient number of occupied positions minus one.
        f[g] += sum(a>0 for a in e)-1
    jac = [dict((e[:j]+(e[j]-1,)+e[j+1:],a*e[j])
                for e,a in f.items() if a*e[j]) for j in range(n)]
    degree = 4*n+1
    index = {e:i for i,e in enumerate(exps(n,degree))}
    pivots = {}
    for shift in exps(n,degree-5):
        for df in jac:
            row = {index[tuple(x+y for x,y in zip(e,shift))]:a%p for e,a in df.items() if a%p}
            while row:
                k = max(row)
                b = row[k]
                if k not in pivots:
                    t = pow(b,-1,p)
                    pivots[k] = {i:a*t%p for i,a in row.items()}
                    break
                for i,a in pivots[k].items():
                    u = (row.get(i,0)-b*a)%p
                    if u:
                        row[i] = u
                    elif i in row:
                        del row[i]
    assert len(pivots) == len(index)
    print("letters",draw,"degree",degree,"full rank",len(index),"mod",p,flush=True)



from functools import lru_cache
from itertools import permutations


def partitions(S):
    if not S:
        yield ()
        return
    for P in partitions(S[1:]):
        yield ((S[0],),)+P
        for j,g in enumerate(P):
            yield P[:j]+((S[0],)+g,)+P[j+1:]


@lru_cache(None)
def local(n):
    """Proper color patterns and unique-source graphical chamber counts."""
    out = Counter()
    for P in partitions(tuple(range(n))):
        k = len(P)
        if n>1 and k==1:
            continue
        color = {i:j for j,g in enumerate(P) for i in g}
        E = [(i,j) for i,j in combinations(range(n),2) if color[i]!=color[j]]
        # Every acyclic orientation admits a topological ordering.
        orient = {tuple((i,j) if p[i]<p[j] else (j,i) for i,j in E)
                  for p in permutations(range(n))}
        mu = sum({j for _,j in edges} == set(range(1,n)) for edges in orient)
        # Second derivation via inclusion-exclusion for connected spanning sets.
        sharp = 0
        for mask in range(1<<len(E)):
            used = [e for j,e in enumerate(E) if mask & (1<<j)]
            reach = {0}
            for _ in range(n):
                for i,j in used:
                    if i in reach or j in reach:
                        reach.update([i,j])
            if len(reach) == n:
                sharp += (-1)**(len(used)+1-n)
        assert mu == sharp
        out[k,len(E)] += mu
    return out


def wall(m):
    def factors(n):
        for (k,b),mu in local(n).items():
            yield b, mu*prod(m-i for i in range(1,k))
    vertex = sum(b*u for b,u in factors(5))
    extra3 = 4*m*vertex
    extra5 = Counter()
    for S in partitions(tuple(range(5))):
        sizes = tuple(sorted(map(len,S),reverse=True))
        r = len(S)
        if r==1:
            continue
        d = 6**(r-1)-sizes.count(1)
        for choices in product(*(factors(n) for n in sizes)):
            mu = prod(u for b,u in choices)
            b = 1+sum(e for e,u in choices)
            extra5[sizes] += (m-1)*m**(r-1)*d*b*mu
    return (m-1)*vertex,extra3,extra5


def root_check():
    adj = ((2,), (3,), (0,3), (1,2,4), (3,5), (4,))
    rows = [(4,3,5,6,4,2),(5,6,10,12,8,4),(4,6,8,12,10,5)]
    for i,v in zip((0,2,4),rows):
        assert [2*v[j]-sum(v[k] for k in a) for j,a in enumerate(adj)] == [
            3*int(j==i) for j in range(6)]
    root = tuple((4*a+b)//3 for a,b in zip(*rows[:2]))
    assert tuple(root) == (7,6,10,12,8,4)
    assert [2*root[j]-sum(root[k] for k in a) for j,a in enumerate(adj)] == [4,0,1,0,0,0]


def totals():
    root_check()
    base,a,b = wall(2)
    print("Common contribution", base, "extra at node 3", a, "extra at node 5", sorted(b.items()))
    assert base==440 and a==3520 and sum(b.values())==77766
    for m in range(13):
        base,a,b = wall(m)
        assert base == 20*(m-1)**3*(12*m*m-15*m+4)
        assert a == 80*m*(m-1)**2*(12*m*m-15*m+4)
        assert sum(b.values()) == m*(m-1)*(11496*m**3-16890*m*m+7790*m-1105)
        d = sum(b.values())-a
        assert d == m*(m-1)*(10536*m**3-14730*m*m+6270*m-785)
        print("m, signed difference, residue", m,d,d%3)
        assert d%3 == (0,0,2)[m%3]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for draw in ((0,1),(0,1,2),(0,1,2,3),(0,1,2,3,3)):
        mac(draw)
    totals()
