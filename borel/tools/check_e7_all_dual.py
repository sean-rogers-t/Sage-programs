"""Check the E7 normalized dual proof via 101 integral cost vectors and two exact residual calculations."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from random import Random

import sympy as sp

nodes = set("1234567")
edges = "13 34 45 56 67 24".split()
nb = lambda i: {q for e in edges if i in e for q in e if q != i}


def conn(C):
    C = set(C)
    while C:
        w = {min(C)}
        while 1:
            n = w | (C & set.union(*(nb(i) for i in w)))
            if w == n:
                break
            w = n
        yield w
        C -= w


srt = lambda x: "".join(sorted(x))


def easy(S):
    seen = set()
    for B in conn(nodes - S):
        pairs = [(i, j) for i in B for j in nb(i) & S]
        if len(pairs) != 1:
            return False
        i, j = pairs[0]
        if len(nb(i) & B) > 1 or j in seen or any(len(nb(h) & B) > 2 for h in B):
            return False
        seen.add(j)
    return True


supports = [
    set(S)
    for k in range(2, 7)
    for S in combinations(sorted(nodes), k)
    if not easy(set(S))
]

witnesses = """12 0212110
123 0122110
123457 2345015
12346 2345105
123467 2345105
12347 0142125
1235 2345014
12356 2345014
123567 2345015
12357 2345015
1236 2344105
12367 2344105
1237 1253130
124 0152111
1245 2334014
12456 2334014
124567 5014213
12457 5014113
1246 2334105
12467 5014113
1247 3032331
125 2334014
1256 0323513
12567 5032341
1257 0233145
126 2514104
1267 5021325
127 0411125
134 2201300
13457 2035014
1346 0321250
13467 2035104
1347 0213222
135 2134014
1356 2035013
13567 2035014
1357 2035014
136 0041211
1367 4014203
137 0014112
14 3550112
145 2233013
1456 2233013
14567 4223102
1457 4223012
146 3332104
1467 2223105
147 2341430
15 0211320
156 2024103
1567 5122015
157 2431053
167 0112252
17 5121110
23 1013110
23457 2235014
2346 2234105
23467 2235104
2347 2031125
235 2234014
2356 2235013
23567 2235014
2357 2235014
236 2234104
2367 2233105
237 4015112
24 1031112
2457 0214013
246 0223104
2467 0214103
247 1022321
25 0223013
256 0214012
2567 0214013
257 0214013
26 0213103
267 1321105
27 0004111
34 3101300
3457 3124013
346 1410350
3467 3124103
347 5302221
35 3223013
356 3124012
3567 3124013
357 3124013
36 2023103
367 3014203
37 4005111
45 0232012
456 0232012
4567 0123012
457 0123012
46 1322103
467 4210453
47 1231420
56 0123011
567 0122014
57 1312051
67 0112102"""
costs = {s: list(map(int, p)) for s, p in map(str.split, witnesses.splitlines())}
assert set(costs).isdisjoint({"13", "16"})
assert set(costs) | {"13", "16"} == set(map(srt, supports))
assert len(costs) == 101


def positions(S):
    return [int(i) - 1 for i in sorted(S)]


C = sp.Matrix(
    [[2 * int(i == j) - int(j in nb(i)) for j in "1234567"] for i in "1234567"]
)
G = 2 * C.inv()
roots = set()


def visit(v):
    if v in roots:
        return
    roots.add(v)
    for i, r in enumerate(C * sp.Matrix(v)):
        if r < 0:
            t = list(v)
            t[i] -= int(r)
            visit(tuple(t))


for v in sp.eye(7).tolist():
    visit(tuple(v))
assert len(roots) == 63


def layer(S):
    J = positions(S)
    return [v for v in sorted(roots) if sum(v[i] for i in J) == 1]


def check_coeffs(A, top):
    rows = A.tolist()
    n = len(rows)
    possible = []
    for mask in product([0, 1], repeat=n):
        if sum(mask) == 0:
            continue
        p = [sum(a * b for a, b in zip(mask, col)) for col in zip(*rows)]
        if min(p) >= 0 and max(p) > 0 or max(p) <= 0 and min(p) < 0:
            continue
        # Includes all identically zero or mixed-sign rows.
        assert sum(mask) > 1 and len({mask[i] for i in top}) > 1
        possible.append(set(i for i, v in enumerate(mask) if v))
    assert not any(u.isdisjoint(v) for u, v in combinations(possible, 2))
    return len(possible)


summary = Counter()
for S, p in costs.items():
    R = layer(S)
    w = sorted((sum(a * b for a, b in zip(p, v)), v) for v in R)
    t, B = [], []
    for c, v in w:
        if sp.Matrix(B + [v]).rank() > len(B):
            B.append(v)
            t.append(c)
        if len(B) == 7:
            break
    U = sp.Matrix(B)
    assert abs(U.det()) == 1
    V = U.inv()
    for c, v in w:
        r = sp.Matrix([v]) * V
        assert sum(r) == 1
        if v not in B:
            assert c > max(k for k, x in zip(t, r) if x)
    top = [i for i in range(7) if t[i] == max(t)]
    assert len(top) >= 2
    A = V.T * G[:, positions(S)]
    summary[len(top), bool(check_coeffs(A, top))] += 1
print("101 flags by (tie size, potential zero sum)", sorted(summary.items()))

U = sp.Matrix(
    [
        list(map(int, v))
        for v in "0000010 0000011 0000110 0001110 0101110 0011110 1000000".split()
    ]
)
V = U.inv()
A = V.T * G[:, positions("16")]
assert A.tolist() == [[-4, -6], [2, 4], [-2, -2], [-2, -2], [4, 6], [6, 8], [4, 4]]
t = [0, 0, 2, 3, 4, 4, 4]
extras = []
for v in layer("16"):
    r = list(sp.Matrix([v]) * V)
    cost = sum(a * b for a, b in zip(t, r))
    high = max(b for a, b in zip(r, t) if a)
    assert cost >= high
    if cost == high and min(r) < 0:
        extras.append(r)
assert sorted(extras) == sorted(
    [[-1, 1] + [int(k == j) for j in range(2, 7)] for k in range(2, 6)]
)
assert (
    check_coeffs(sp.Matrix([list(A[0, :] + A[1, :])] + A.tolist()[2:]), [3, 4, 5]) == 3
)
print("16 collapsed binary verified")


# Formal stationary value for exterior square in six letters.
def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def angular(u, m):
    n = 6
    Z = []
    for J in combinations(range(n), 2):
        v = [Q(int(i in J)) - Q(1, 3) for i in range(n)]
        Z.append((v, dot(u, v), [Q(1)], [None]))
    assert sum(v[0] * (v[0] - v[1]) for v, e, b, y in Z) / len(Z) == Q(4, 15)
    out = [0]
    for k in range(1, m + 1):
        G = [Q(0)] * n
        for v, e, b, y in Z:
            y.append(Q(0))
            b.append(Q(1) * sum(j * y[j] * b[k - j] for j in range(1, k)) / k)
        T = [
            sum(b[j] + (e * b[j - 1] if j else 0) for v, e, b, y in Z)
            for j in range(k + 1)
        ]
        inv = [Q(1) / len(Z)]
        for i in range(1, k + 1):
            inv.append(-sum(T[j] * inv[i - j] for j in range(1, i + 1)) / len(Z))
        for v, e, b, y in Z:
            val = sum(
                (b[j] + (e * b[j - 1] if j else 0)) * inv[k - j] for j in range(k + 1)
            )
            for i, vj in enumerate(v):
                G[i] += val * vj
        out.append(sum(j * T[j] * inv[k - j] for j in range(1, k + 1)) / k)
        for v, e, b, y in Z:
            y[k] = -dot(v, G) * Q(15, 4)
            b[k] += y[k]
    return out


def parts(d, S):
    if not d:
        yield ()
        return
    for j in S:
        if j <= d:
            for R in parts(d - j, [i for i in S if i >= j]):
                yield (j,) + R


rng = Random(11)
samples = []
for _ in range(9):
    u = [rng.randrange(-6, 7) for _ in range(5)]
    u.append(-sum(u))
    samples.append((u, angular(u, 6)))
for k, q in enumerate([Q(-2, 15), Q(2, 45), Q(1, 120), Q(-1, 30), Q(91, 2880)], 2):
    parts_k = list(parts(k, range(2, 7)))
    M = sp.Matrix(
        [[prod(sum(v**j for v in u) for j in D) for D in parts_k] for u, _ in samples]
    )
    y = sp.Matrix([a[k] for _, a in samples])
    assert M.rank() == M.cols == M.row_join(y).rank()
    assert next(iter(sp.linsolve((M, y))))[parts_k.index((k,))] == q
print("13 primitive stationary coefficients through degree six verified")
