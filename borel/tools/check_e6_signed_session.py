"""Finite structural checks for E6_SIGNED_SESSION.md.

Run from borel with python tools/check_e6_signed_session.py (Python 3.9+).
No files, network, Sage, or precomputed root/character tables needed.
The finite root data do not depend on the labels. The full alternants
are independent coefficient checks at representative weights only.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from math import prod
from itertools import combinations


def unit(n, i):
    return tuple(int(i == j) for j in range(n))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mul(A, v):
    return tuple(dot(r, v) for r in A)


def inv(A):
    n = len(A)
    a = [list(map(Q, row + unit(n, i))) for i, row in enumerate(A)]
    for i in range(n):
        b = a[i][i]
        a[i] = [v / b for v in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    return [tuple(row[n:]) for row in a]


edges = [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4)]
A = [tuple(2 if i == j else -int((min(i, j), max(i, j)) in edges)
           for j in range(1, 7)) for i in range(1, 7)]
B = inv(A)
B3 = [tuple(int(3 * x) for x in row) for row in B]
assert all(B3[i][j] == 3 * B[i][j] for i in range(6) for j in range(6))
assert B3[0] == (4, 3, 5, 6, 4, 2)
assert B3[-1] == (2, 3, 4, 6, 5, 4)
# Projected endpoints pair dually with omega1 and omega6.
G = inv([(B[i][0], B[i][-1]) for i in (0, 5)])
assert G == [(1, Q(-1, 2)), (Q(-1, 2), 1)]
D = [row[1:5] for row in A[1:5]]
E = inv(D)
# Vector coordinates for the D4 simple roots in Bourbaki order 2,3,4,5.
Dvec = [(1, -1, 0, 0), (0, 0, 1, -1), (0, 1, -1, 0), (0, 0, 1, 1)]
assert [tuple(dot(v, w) for w in Dvec) for v in Dvec] == D
assert all(2 * t == int(2 * t) for row in E for t in row)


def reflect(wt, i):
    # Dynkin labels, zero-based node.
    b = wt[i]
    return tuple(v - b * m for v, m in zip(wt, A[i]))


def orbit(start, subset=range(6)):
    seen = {start: 1}
    queue = deque([start])
    while queue:
        wt = queue.popleft()
        for i in subset:
            v = reflect(wt, i)
            if v not in seen:
                queue.append(v)
                seen[v] = -seen[wt]
    return seen


def d4vec(wt):
    co = mul(E, wt[1:5])
    return tuple(dot(co, row) for row in zip(*Dvec))


roots = orbit(A[0])
assert len(roots) == 72
pos = [mul(B, r) for r in roots if min(mul(B, r)) >= 0]
assert len(pos) == 36
assert Counter((v[0], v[5]) for v in pos) == {
    (0, 0): 12, (1, 0): 8, (0, 1): 8, (1, 1): 8}
central = {d4vec(r) for r in roots if mul(B, r)[0] == mul(B, r)[5] == 0}
assert len(central) == 24
diffs = set()
for r in roots:
    v = d4vec(r)
    for i, j in combinations(range(4), 2):
        u = tuple(-2 * x if k in (i, j) else 0 for k, x in enumerate(v))
        diffs.add(u)
assert central <= diffs

for e in (0, 5):
    om = unit(6, e)
    defects = [mul(B, tuple(x - y for x, y in zip(om, wt)))
               for wt in orbit(om)]
    assert len(defects) == 27
    assert defects.count(unit(6, e)) == 1
    assert all(min(v) >= 0 and v[e] in (1, 2) for v in defects if any(v))
    adj = 2 if e == 0 else 4
    assert all(v[adj] >= 1 for v in defects if sum(v) > 1)
    # Compute a longest D5 element by descending chamber moves.
    sub = [i for i in range(6) if i != e]
    v = (1,) * 6
    word = []
    while any(v[i] > 0 for i in sub):
        i = next(i for i in sub if v[i] > 0)
        word.append(i)
        v = reflect(v, i)
    assert len(word) == 20
    for j in range(1, 5):
        v = A[j]
        for i in word:
            v = reflect(v, i)
        assert tuple(-x for x in v) in A[1:5]
    # Here e is omitted, so the other end f is reflected.
    f = 5 - e
    for j in (e, f):
        v = A[j]
        for i in word:
            v = reflect(v, i)
        co = mul(B, v)
        assert (co[e], co[f]) == ((1, 1) if j == e else (0, -1))
print("Root count, D4 difference lattice, plane reflections, both 27-coset gaps passed.")


def alternant(shift):
    """Full 51840-term alternant, 12th derivative along rho_D4.

    Return numerator indexed by outside defects. For strictly dominant
    shift every orbit element has a unique Weyl preimage.
    """
    W = orbit(shift)
    assert len(W) == 51840
    top = mul(B3, shift)
    # 2*rho_D4 as an integer combination of the D4 simple roots
    h = tuple(int(2 * sum(row)) for row in E)
    assert mul(D, h) == (2,) * 4
    ans = defaultdict(int)
    for wt, sign in W.items():
        i = (top[0] - dot(B3[0], wt)) // 3
        j = (top[5] - dot(B3[5], wt)) // 3
        ans[i, j] += sign * dot(h, wt[1:5]) ** 12
    return {k: x for k, x in ans.items() if x}


def denominator():
    p = {(0, 0): 1}
    for v in pos:
        i, j = int(v[0]), int(v[5])
        if i or j:
            q = Counter(p)
            for (k, l), x in p.items():
                q[k + i, l + j] -= x
            p = {k: x for k, x in q.items() if x}
    return p


def edge_order(num, i):
    # Test angular jet at y=-1 by substituting x2=-exp(u).
    row = {j: x for (k, j), x in num.items() if k == i}
    assert row
    for d in range(len(row)):
        if sum(x * (-1)**j * j**d for j, x in row.items()):
            return d
    raise AssertionError("Vandermonde matrix must separate the powers")


den = alternant((1,) * 6)
c = den[0, 0]
assert den == {k: c * x for k, x in denominator().items()}
assert den[0, 1] == den[1, 0] == -8 * c
samples = [
    (1, 1, 1, 1, 1, 1),  # all shifted labels even
    (2, 1, 1, 1, 3, 1),  # balanced, non-self-dual, eightfold edge
    (2, 1, 1, 1, 1, 1),  # unbalanced, eightfold edge
    (4, 1, 5, 3, 1, 3),  # larger gap
    (1, 2, 3, 4, 5, 6),  # mixed parity
]
for labels in samples:
    shift = tuple(t + 1 for t in labels)
    a3, *_, b3 = mul(B3, labels)
    assert 2 * a3 > b3 and 2 * b3 > a3
    if a3 == b3:
        assert a3 % 3 == 0
    num = alternant(shift)
    dim = prod(Q(dot(v, shift), sum(v)) for v in pos if not v[0] and not v[5])
    assert num[0, 0] == c * dim
    assert (0, 1) not in num and (1, 0) not in num
    assert all(i in (0, shift[0]) or i >= shift[0] + shift[2] for i, j in num)
    orders = edge_order(num, 0), edge_order(num, shift[0])
    if all(t % 2 == 0 for t in shift[1:]):
        assert orders == (8, 1 if shift[0] % 2 else 8)
        if shift[0] % 2 and a3 == b3:
            assert a3 % 6 == 0
    print(labels, "projected vertex", Q(a3, 3), Q(b3, 3), "edge orders", orders)
print("Full alternant denominator, top and first layers, and sample edge jets passed.")
