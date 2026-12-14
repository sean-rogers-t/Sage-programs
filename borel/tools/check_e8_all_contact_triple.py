"""Exact rank-two algebra and E8 geometry in E8_ALL_CONTACT_TRIPLE.md."""

from itertools import combinations, product
from collections import Counter
import sympy as sp


# Euclidean roots, independent of any cost or E8 checker.
def e(i):
    return sp.eye(8).row(i)


simples = sp.Matrix.vstack(
    (e(0) + e(7) - sum((e(i) for i in range(1, 7)), sp.zeros(1, 8))) / 2,
    e(0) + e(1),
    *(e(i) - e(i - 1) for i in range(1, 7)),
)
roots = [
    a * e(i) + b * e(j)
    for i, j in combinations(range(8), 2)
    for a, b in product((-1, 1), repeat=2)
]
roots += [sp.Matrix([u]) / 2 for u in product((-1, 1), repeat=8) if sum(u) % 4 == 0]
simple_coordinates = sp.Matrix.vstack(*roots) * simples.inv()
assert all(c.is_Integer for c in simple_coordinates)
positive = [
    tuple(map(int, row)) for row in simple_coordinates.tolist() if min(row) >= 0
]
assert len(set(positive)) == 120
A = (simples * simples.T).tolist()
pairs = [(i, j) for i, j in combinations(range(8), 2) if A[i][j] == -1]
assert len(pairs) == 7


def support(v):
    return set(i for i, a in enumerate(v) if a)


def pairing(v, i):
    return sum(a * b for a, b in zip(v, A[i]))


for i, j in pairs:
    orth = [r for r in positive if pairing(r, i) == pairing(r, j) == 0]
    assert len(orth) == 36 and sp.Matrix(orth).rank() == 6
    assert sum(support(r) <= {i, j} for r in positive) == 3

# Connected D can be read off the support of any positive root.
Ds = {tuple(sorted(support(r))) for r in positive if 1 < len(support(r)) < 8}
assert all(tuple(int(i in D) for i in range(8)) in positive for D in Ds)


def orbit(D, k):
    v = tuple(int(i == k) for i in D)
    walk = [v]
    seen = set(walk)
    for v in walk:
        for l, j in enumerate(D):
            if v[l]:
                u = tuple(a - v[l] * A[j][i] for a, i in zip(v, D))
                if u not in seen:
                    seen.add(u)
                    walk.append(u)
    return seen


stats = Counter()
for D in sorted(Ds):
    ends = [(i, j) for i in D for j in range(8) if j not in D and A[i][j] == -1]
    assert len(ends) == len({j for i, j in ends})
    for k, outside in ends:
        O = orbit(D, k)
        for i, j in pairs:
            if i not in D or j not in D:
                continue
            ii, jj = D.index(i), D.index(j)
            tests = {(v[ii], v[jj]) for v in O}
            assert any(x or y for x, y in tests)
            for x, y in tests:
                if x or y:
                    assert sorted(map(abs, (x, y, x + y))) == [0, 1, 1]
            stats[len(D)] += 1

# Taylor determinant, cubic and first shifted term. The three log shifts
# are (a+b, b, 0). The first two common powers are normalized to 1.
m, n, a, b, t = sp.symbols("m n a b t")
ratios = sp.symbols("x1 x2 x3")
logs = sp.symbols("z1 z2 z3")


def tay(h):
    return 1 + h + h**2 / 2 + h**3 / 6


base = (
    sp.Matrix([[1, tay(m * t * z), tay(n * t * z)] for z in (a + b, b, 0)])
    .det()
    .expand()
)
assert all(base.coeff(t, i) == 0 for i in range(3))
leading = sp.factor(base.coeff(t, 3))
assert sp.expand(leading + m * n * (n - m) * a * b * (a + b) / 2) == 0
Q = sp.hessian(a * b * (a + b), (a, b))
assert sp.expand(Q.det() + 4 * (a * a + a * b + b * b)) == 0
shift = (
    sp.Matrix(
        [[1, 1 + m * t * z, x * (1 + (n + 1) * t * z)] for x, z in zip(ratios, logs)]
    )
    .det()
    .expand()
)
assert shift.coeff(t, 0) == 0
assert all(
    sp.expand(
        shift.coeff(t, 1).coeff(logs[i])
        - m * (ratios[(i + 1) % 3] - ratios[(i + 2) % 3])
    )
    == 0
    for i in range(3)
)
print("E8 orthogonal A2 checks", len(pairs), "components", len(Ds))
print("E8 D / outside node / internal pair checks by rank", dict(stats))
print("Leading cubic", leading, " Hessian determinant", Q.det())


# If a single node is removed, find all A2 connected components left.
rows = sp.Matrix(A).inv()
possible = []
for i, j in pairs:
    near = {k for k in range(8) if k not in (i, j) and (A[i][k] or A[j][k])}
    if len(near) == 1:
        (k,) = near
        possible.append((i + 1, j + 1, k + 1))
        assert all(rows[k, v] < rows[i, v] + rows[j, v] for v in (i, j))
assert possible == [(1, 3, 4), (7, 8, 6)]
print("Single deletion A2 and heights", possible)
