"""Check the common-end theorem's first layer directly against root moments.

Run with ordinary Python. Integer root strings and rational linear algebra
only. Supports are exhaustive in E6,E7,E8. The rational substitutions test
the matrix identities, not the finite-exception conclusion.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def det(M):
    a = [list(map(F, row)) for row in M]
    d = F(1)
    for j, row in enumerate(a):
        if not row[j]:
            i = next((i for i in range(j+1, len(a)) if a[i][j]), None)
            if i is None:
                return F(0)
            a[i], a[j] = a[j], a[i]
            row = a[j]
            d = -d
        d *= row[j]
        for other in a[j+1:]:
            k = other[j]/row[j]
            if k:
                for l in range(j+1, len(a)):
                    other[l] -= k*row[l]
    return d


def positive(C):
    n = len(C)
    todo = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    seen = set(todo)
    while todo:
        x = todo.pop()
        for i in range(n):
            k = dot(C[i], x)
            if k < 0:
                a = list(x)
                a[i] -= k
                if tuple(a) not in seen:
                    todo.append(tuple(a))
                    seen.add(tuple(a))
    return seen


def components(I, nbr):
    unseen = set(I)
    while unseen:
        stack = [unseen.pop()]
        comp = set(stack)
        while stack:
            new = unseen & nbr[stack.pop()]
            comp |= new
            unseen -= new
            stack.extend(new)
        yield comp


def diagram_chains(I, nbr):
    chains = []
    for C in components(I, nbr):
        attach = {i for i in C if nbr[i]-I}
        if len(attach) != 1:
            return None
        i = attach.pop()
        nodes, neighbors = [i], nbr[i]-I
        while len(nodes) < len(C):
            fresh = (nbr[nodes[-1]] & C)-set(nodes)
            if len(fresh) != 1:
                return None
            nodes.extend(fresh)
        chains.append((nodes, neighbors))
    return chains


def test_layer(J, chains, roots, z):
    n = len(z)
    a = [F((i+2)**2) if i in J else F(0) for i in range(n)]
    U = {j: F(z[j]) for j in J}
    data = []
    for nodes, N in chains:
        d = len(nodes)+1
        B = sum(a[j] for j in N)
        t = [F(1)]
        for l, i in enumerate(nodes, 1):
            a[i] = B*(d-l)/d
            t.append(t[-1]*z[i])
        for j in N:
            U[j] *= sum(t)
        data.append((nodes, N, B, [x/sum(t) for x in t]))
    H = sum(a[j]**2/U[j] for j in J)
    v = [a[j]/U[j] if j in J else F(0) for j in range(n)]
    pred = prod(U.values())
    for nodes, N, B, p in data:
        S = sum(U[j] for j in N)
        d = len(p)
        eta = [B/(d*S*x) for x in p]
        h = sum(1/x for x in p)/d**2-1
        H += B*B*h/S
        for l, i in enumerate(nodes, 1):
            v[i] = eta[l]-eta[l-1]
        for j in N:
            v[j] += B*h/S-(sum(eta)/d-eta[0])
        pred *= S**(d-1)*prod(p)
    M = [[0]*n for _ in range(n)]
    W = [0]*n
    for b in roots:
        t = prod(x**k for x, k in zip(z, b))
        for i, bi in enumerate(b):
            if bi:
                W[i] += t*bi
                for j, bj in enumerate(b):
                    M[i][j] += t*bi*bj
    assert det(M) == pred
    assert [dot(row, v) for row in M] == a
    assert dot(a, v) == H
    assert dot(W, v) == sum(a[j] for j in J)


def check(n):
    C = [[2*int(i == j) for j in range(n)] for i in range(n)]
    for i, j in [(0, 2), (1, 3)] + [(k, k+1) for k in range(2, n-1)]:
        C[i][j] = C[j][i] = -1
    roots = positive(C)
    assert len(roots) == {6: 36, 7: 63, 8: 120}[n]
    nbr = [{k for k in range(n) if row[k] < 0} for row in C]
    accepted = Counter()
    for mask in range(2**n-1):
        I = {i for i in range(n) if mask & (1 << i)}
        J = set(range(n))-I
        layer = {b for b in roots if sum(b[j] for j in J) == 1}
        # Directly test chain condition via active-height-one strings.
        passes = True
        for K in components(I, nbr):
            cols = {}
            for j in J:
                a = {tuple(b[i] for i in sorted(K)) for b in layer if b[j]}
                if len(a) > 1:
                    cols[j] = a
            first = next(iter(cols.values()))
            passes &= len(first) == len(K)+1 and all(s == first for s in cols.values())
        chains = diagram_chains(I, nbr)
        assert passes == (chains is not None)
        if chains is None:
            continue
        accepted[len(I)] += 1
        intervals = set()
        for j in J:
            ranges = [range(len(nodes)+1 if j in N else 1) for nodes, N in chains]
            for choices in product(*ranges):
                b = [0]*n
                b[j] = 1
                for k, (nodes, _) in zip(choices, chains):
                    for i in nodes[:k]:
                        b[i] = 1
                intervals.add(tuple(b))
        assert intervals == layer
        for z in (list(range(2, n+2)), list(range(3, 3+2*n, 2))):
            test_layer(J, chains, layer, z)
    print(f"E{n} {sum(accepted.values())}/{2**n-1} supports by number "
          f"of zero labels {sorted(accepted.items())}")


if __name__ == "__main__":
    for r in range(6, 9):
        check(r)

