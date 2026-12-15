"""Independent exact checks for the theorem requiring one common-end chain.

Enumerate supports and all eligible components, construct the full first
root layer by reflections, check separation of the chosen chain, then solve
the uncentered moment matrix over Q and compare the centered identities.
This is an arithmetic check, not a proof of the degree bound or uniqueness.
"""

from collections import Counter
from fractions import Fraction as F
from math import prod

from check_adjacent_active_single_fold import cartan, solve
from check_chain_single_fold import components, dot, positive


def eligible(K, nbr, J):
    inside = {i for i in K if nbr[i]&J}
    if len(inside)!=1:
        return []
    path = [inside.pop()]
    while len(path)<len(K):
        more = (nbr[path[-1]]&K)-set(path)
        if len(more)!=1:
            return []
        path.extend(more)
    return path


def mean(rows, n):
    return [F(sum(b[i] for b in rows),len(rows)) for i in range(n)]


def test(C, a, J, G, path, N):
    n = len(C)
    d = len(path)+1
    rem = sorted(set(range(n))-J-set(path))
    z = [F(i+2) for i in range(n)]
    powers = {b:prod(x**k for x,k in zip(z,b)) for rows in G.values() for b in rows}
    M = [[F(0) for _ in range(n)] for i in range(n)]
    for b,w in powers.items():
        for i,bi in enumerate(b):
            if bi:
                for j,bj in enumerate(b):
                    M[i][j] += w*bi*bj
    v = solve(M,a)
    U = {j:sum(powers[b] for b in rows) for j,rows in G.items()}
    B = sum(a[j] for j in N)
    S = sum(U[j] for j in N)
    x = [F(1)]
    for i in path:
        x.append(x[-1]*z[i])
    p = [q/sum(x) for q in x]
    h = sum(1/q for q in p)/d**2-1
    assert [v[i] for i in path] == [
        B/(d*S)*(1/p[k+1]-1/p[k]) for k in range(d-1)
    ]
    H0 = F(0)
    for j,rows in G.items():
        beta = mean(rows,n)
        residuals = {tuple(b[i] for i in rem) for b in rows}
        pairs = {(tuple(b[i] for i in rem),tuple(b[i] for i in path)) for b in rows}
        assert pairs == {(r,tuple(int(i<k) for i in range(d-1)))
                         for r in residuals for k in range(d if j in N else 1)}
        mean_pairing = sum(
            powers[b]*sum((b[i]-beta[i])*v[i] for i in rem) for b in rows
        )/U[j]
        pred = a[j]/U[j]-mean_pairing
        H0 += a[j]*pred
        assert dot(v,beta) == pred + (B*h/S if j in N else 0)
    assert dot(v,a) == H0+B*B*h/S


def check(kind, n):
    C=cartan(kind,n)
    nbr=[{i for i,c in enumerate(row) if c<0} for row in C]
    roots=positive(C)
    exclusions={frozenset(i for i,b in enumerate(labels) if b)
                for x in roots if min(labels := [dot(row,x) for row in C])>=0}
    counts=Counter()
    missing=[]
    for mask in range(1,2**n):
        J={i for i in range(n) if mask&(1<<i)}
        cut=any(nbr[i]&J for i in J)
        I=set(range(n))-J
        G={j:[b for b in roots if b[j]==sum(b[k] for k in J)==1] for j in J}
        a=solve(C,[i+1 if i in J else 0 for i in range(n)])
        one=False
        for K in components(I,nbr):
            path=eligible(K,nbr,J)
            if not path:
                continue
            N=nbr[path[0]]&J
            if any(C[i][j]*C[j][i]!=1 for i in path for j in nbr[i]):
                continue
            test(C,a,J,G,path,N)
            counts['tested']+=1
            one=True
        counts['one']+=one
        counts['union']+=cut or one
        if one and not cut and J in exclusions:
            counts['root qualification']+=1
        if not one and not cut:
            missing.append(''.join(str(i+1) for i in sorted(J)))
    print(kind+str(n),dict(counts))
    if kind=='E':
        print('  outside both diagram conditions',','.join(missing))


if __name__=='__main__':
    for t in 'ABCD':
        check(t,6)
    check('F',4)
    for n in (6,7,8):
        check('E',n)

