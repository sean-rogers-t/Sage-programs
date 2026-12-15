"""Check every admissible active edge against individual roots.

Types A3,A6,B3,B6,C3,C6,D6,E6,E7,E8,F4. Exact rational
specialization at uniform inactive letters with opposite active block
scales. This checks identities and eligibility, not global uniqueness.
"""

from collections import Counter
from fractions import Fraction as F


from check_chain_single_fold import det, dot, positive


def cartan(kind, n):
    C = [[2*int(i == j) for j in range(n)] for i in range(n)]
    links = [(k, k+1) for k in range(n-1)]
    if kind == 'D':
        links[-1] = (n-3, n-1)
    if kind == 'E':
        links = [(0, 2), (1, 3)]+links[2:]
    for i, j in links:
        C[i][j] = C[j][i] = -1
    if kind == 'B':
        C[-1][-2] = -2
    if kind == 'C':
        C[-2][-1] = -2
    if kind == 'F':
        C[2][1] = -2
    return C


def solve(C, y):
    # Exact Gauss-Jordan.
    a = [list(map(F, row))+[F(t)] for row, t in zip(C, y)]
    for j, row in enumerate(a):
        if not row[j]:
            i = next(i for i in range(j+1, len(a)) if a[i][j])
            a[i], a[j] = a[j], a[i]
            row = a[j]
        row[:] = [t/row[j] for t in row]
        for k, b in enumerate(a):
            if k != j and b[j]:
                b[:] = [t-b[j]*u for t, u in zip(b, row)]
    return [row[-1] for row in a]


def checks(kind, n):
    C = cartan(kind, n)
    nodes = range(n)
    roots = positive(C)
    assert len(roots) == dict(A=n*(n+1)//2, B=n*n, C=n*n,
                              D=n*(n-1), E={6:36, 7:63, 8:120}.get(n),
                              F=24)[kind]
    eligible = Counter()
    cuts = 0
    for mask in range(1, 2**n):
        J = {i for i in nodes if mask & (1 << i)}
        edges = [(j, k) for j in J for k in J if j < k and C[j][k]]
        if not edges:
            continue
        eligible[len(J)] += 1
        a = solve(C, [j+1 if j in J else 0 for j in nodes])
        G = {j: [b for b in roots if b[j] == sum(b[k] for k in J) == 1]
             for j in J}
        means = {j: [F(sum(b[k] for b in s), len(s)) for k in nodes]
                 for j, s in G.items()}
        assert [sum(a[j]*means[j][k] for j in J) for k in nodes] == a
        for i in set(nodes)-J:
            ei = tuple(int(k == i) for k in nodes)
            assert any(tuple(x-y for x,y in zip(b,c)) == ei
                       for s in G.values() for b in s for c in s)
        for j, k in edges:
            cuts += 1
            left, todo = {j}, [j]
            while todo:
                h = todo.pop()
                fresh = {i for i in nodes if C[h][i]<0 and i not in left
                         and (h, i) != (j, k)}
                todo.extend(fresh)
                left |= fresh
            assert k not in left
            for q, s in G.items():
                assert all(all(not b[i] or ((i in left) == (q in left))
                               for i in nodes) for b in s)
            A = sum(a[i] for i in J & left)
            B = sum(a[i] for i in J-left)
            c = {i: A if i in left else -B for i in J}
            z = {b: a[i]*c[i]/len(s) for i,s in G.items() for b in s}
            # Evaluate the matrix and derivative by summing individual
            # powers first, without the block formulas or centering.
            M = [[F(0) for _ in nodes] for i in nodes]
            for b, w in z.items():
                for i, bi in enumerate(b):
                    if bi:
                        for h,bh in enumerate(b):
                            M[i][h] += bi*bh*w
            assert det(M)
            v = solve(M,a)
            assert v == [1/c[i] if i in J else 0 for i in nodes]
            assert dot(v,a) == 0
            assert sum(z[b]*dot(v,b)**3 for b in z) > 0
            assert sum(z[b]*dot(v,b) for b in z if b[j] or
                       any(b[i] for i in left)) == A
    print(kind+str(n), sum(eligible.values()), 'supports,', cuts, 'cuts')


if __name__ == '__main__':
    for kind in 'ABC':
        checks(kind, 3)
        checks(kind, 6)
    checks('D', 6)
    checks('F', 4)
    for rank in (6,7,8):
        checks('E', rank)


