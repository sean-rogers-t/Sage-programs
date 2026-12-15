"""Exact E8 path tests for the general polytope degree theorem."""

from itertools import product
from collections import Counter
from sympy import Matrix

E = [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4)]
I = set(range(1, 9))
A = Matrix(8, 8, lambda i, j: 2 * (i == j) - int((min(i, j) + 1, max(i, j) + 1) in E))
B = A.inv()
assert B.det() == 1
assert all(4 * max(B.row(i)) <= sum(B.row(i)) for i in range(8))


def component(S, i):
    seen = {i}
    while True:
        new = seen | {j for j in S if any(A[j - 1, k - 1] == -1 for k in seen)}
        if seen == new:
            return seen
        seen = new


tests = Counter()
for mask in range(1, 255):
    J = {i for i in I if mask >> (i - 1) & 1}
    if component(J, min(J)) != J:
        continue
    far = {j for j in I - J if all(A[i - 1, j - 1] == 0 for i in J)}
    U = sorted(J)
    rows = [i - 1 for i in U]
    M = A.extract(rows, rows)
    D = M.inv()
    s = len(J)
    adj = {i: {j for j in J if A[i - 1, j - 1] == -1} for i in J}
    if max(map(len, adj.values())) <= 2:
        path = [next(i for i in U if len(adj[i]) <= 1)]
        while len(path) < s:
            path.append(next(iter(adj[path[-1]] - set(path))))
        n = s + 1
        tests[("path", s, bool(far))] += 1
        if s <= 3:
            assert far
        charge = Matrix([[path.index(i) + 1 for i in U]])
        assert M.det() == n and all(z % n == 0 for z in charge * M)
        assert all(n * max(D.row(i)) <= 2 * sum(D.row(i)) for i in range(s))
        continue
    # Verify triviality on each non-path component using only the
    # first three congruences.  Denominators divide 2, 3 or 4.
    m = int(M.det())
    assert m in (2, 3, 4)
    tests[("other", s, m)] += 1
    for a in product(range(m), repeat=s):
        if m % 2 == 0 and any(v % 2 for v in a):
            continue
        if m == 3 and len(set(a)) > 1:
            continue
        if m == 4 and any(
            (a[U.index(i)] + 2 * a[U.index(j)] + 3 * a[U.index(k)]) % 4
            for j in U
            for i in adj[j]
            for k in adj[j]
            if i < k
        ):
            continue
        assert all(v.is_Integer for v in D * Matrix(a))

for key in sorted(tests):
    print(key, tests[key])
print("All diagram and degree tests passed.")
