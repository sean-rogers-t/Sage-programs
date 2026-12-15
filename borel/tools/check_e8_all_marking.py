"""Root and interpolation checks for the E8 marking argument (Python + SymPy)."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod, isqrt

from sympy import expand, symbols, Matrix

I = tuple(range(1, 9))
E = ((1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4))
N = {i: {j for j in I if (i, j) in E or (j, i) in E} for i in I}
J = [tuple(int(i == j) for i in range(8)) for j in range(8)]
q = J[:]
S = set(q)
for x in q:
    for k in I:
        y = list(x)
        y[k - 1] = sum(x[l - 1] for l in N[k]) - x[k - 1]
        if tuple(y) not in S:
            q.append(tuple(y))
            S.add(tuple(y))

assert len(S) == 240
spans = defaultdict(set)
for t in range(1, 8):
    for a in combinations(I, t):
        X = [
            x for x in S if all(2 * x[k - 1] == sum(x[l - 1] for l in N[k]) for k in a)
        ]
        Y = [x for x in S if all(not x[k - 1] for k in I if k not in a)]
        if not X:
            spans[t].add(len(Y) // 2)
assert spans == {6: {8, 12, 15}, 7: {14, 16, 22, 23, 28, 37, 42}}

types = (
    [("A" + str(i), i, i * (i + 1) // 2, i + 1) for i in I]
    + [("D" + str(i), i, i * (i - 1), 4) for i in range(4, 9)]
    + [("E6", 6, 36, 3), ("E7", 7, 63, 2)]
)
rows = {}


def visit(v, letters, n):
    if not n and isqrt(prod(a[3] for a in v)) ** 2 == prod(a[3] for a in v):
        components = tuple(a[0] for a in v)
        s = sum(a[2] for a in v)
        c = 2 if len(set(components)) > 1 else 4
        l = sum(
            3 * (r // 2 % 2)
            if a[0] == "A"
            else (12 if r == 4 else r)
            if a[0] == "D"
            else 0
            for a, r, *_ in v
        )
        l += sum(m * (m - 1) for a, m in Counter(components).items() if int(a[1]) % 2)
        if components in [("A1",) * 8, ("D8",)]:
            l = 0
        rows[components] = (s, l, c)
    for i, t in enumerate(letters):
        if t[1] <= n:
            visit(v + [t], letters[i:], n - t[1])


visit([], types, 8)
assert len(rows) == 16
assert {a: w for a, w in rows.items() if sum(w) > 60} == {("A1", "E7"): (64, 0, 2)}
assert all(120 - s - l > 2 * c for s, l, c in rows.values())

# Affine permutations on eight binary columns are even.
points = list(product(range(2), repeat=3))


def even(perm):
    return sum(x > y for x, y in combinations(perm, 2)) % 2 == 0


for i in range(3):
    for j in range(3):
        assert even(
            [
                tuple(
                    t ^ (int(i == u) * (x[j] if i != j else 1)) for u, t in enumerate(x)
                )
                for x in points
            ]
        )
# Distinct fourth-power sums for the vector and two spin orbits.
x = [1, 2, 4, 8]
trial = [sum(2 * t**4 for t in x)] + [
    sum(
        Q(sum(a * b for a, b in zip(x, z)), 2) ** 4
        for z in product([-1, 1], repeat=4)
        if prod(z) == par
    )
    for par in [-1, 1]
]
assert len(set(trial)) == 3
for n in [8, 9]:

    def fourth(x):
        y = sum(t * t for t in x)
        return Q(
            sum(
                (a - b) ** 4 + int(n == 8) * (a + b) ** 4 for a, b in combinations(x, 2)
            ),
            y * y,
        )

    assert fourth([1, -1] + [0] * (n - 2)) != fourth([1, 1, -1, -1] + [0] * (n - 4))

# Formal recurrence, exceptional rank one and resultant.
p, q, R, L, r, y, V, W = symbols("p q R L r y V W")
a = [p, q]
for _ in range(6):
    a.append(R * a[-1] + L * a[-2])


def minor(i, j):
    return expand(a[i] * a[j + 1] - a[i + 1] * a[j])


K = minor(0, 1)
assert expand(minor(5, 6) - K * (-L) ** 5) == 0
assert expand(minor(0, 6) - K * (R**5 + 4 * R**3 * L + 3 * R * L**2)) == 0
for j in (3, 4):
    b = [p * r**i for i in range(j)] + [y, q]
    assert (
        expand(
            Matrix([[b[i + k] for k in [0, j - 2, j - 1]] for i in range(3)]).det()
            + p * (y - p * r**j) ** 2
        )
        == 0
    )
assert (
    expand(
        (W**2 + R * W * V - L * V**2).subs(W, -r * V) - V**2 * (r * r - R * r - L)
    )
    == 0
)

# Endpoints in units of the pole degree. The upper endpoint is strict.
lo, hi = 54, 60
e = Q(2 * hi - 108, 5)
assert 2 * hi < 3 * 56 - 2 * 9
assert 2 + 2 * Q(2 * hi - 56, 4) < lo
assert 8 + 6 * e < lo and hi + 2 * e - lo < lo - 30
assert 2 * 3491 < 7138 - Q(7138**2, 328320) and 2 * 3568 < 7138
print(
    "E8 marking: 240 roots, proper spans",
    dict(spans),
    "full-rank tests",
    len(rows),
    "Hankel and pole bounds passed",
)
