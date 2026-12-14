"""Ternary spanning and transvections for E6_ALL_CUBIC.md."""

from itertools import product, combinations

I = range(6)
ed = {(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)}
N = [{k for k in I if (j, k) in ed or (k, j) in ed} for j in I]
C = [[2 * int(i == j) - int(j in N[i]) for i in I] for j in I]
dot = lambda v, w: sum(a * b for a, b in zip(v, w))


def orbit():
    a = [(1, 0, 0, 0, 0, 0)]
    for v in a:
        for i in I:
            u = tuple(x - v[i] * y for x, y in zip(v, C[i]))
            if u not in a:
                a.append(u)
    return a


def red(B, p):
    a = [list(v) for v in B]
    pivot = 0
    for j in range(len(a[0])):
        h = next((i for i in range(pivot, len(a)) if a[i][j] % p), None)
        if h is None:
            continue
        a[h], a[pivot] = a[pivot], a[h]
        a[pivot] = [x * pow(a[pivot][j], -1, p) % p for x in a[pivot]]
        for i in range(pivot + 1, len(a)):
            if a[i][j] % p:
                a[i] = [(x - y * a[i][j]) % p for x, y in zip(a[i], a[pivot])]
        pivot += 1
    return pivot


V = orbit()
print(len(V))
from sympy import Matrix

B = (3 * Matrix(C).inv()).tolist()
B = [list(map(int, r)) for r in B]
M = [[dot(v, [dot(r, w) for r in B]) for w in V] for v in V]

J = range(27)
T = [S for S in combinations(J, 3) if all(M[i][j] == 1 for i, j in combinations(S, 2))]
assert all(M[i][i] == 4 for i in J)
assert {M[i][j] for i, j in combinations(J, 2)} == {1, -2}
for v in product((1, -2), repeat=3):
    assert 6 * sum(y * y for y in v) - sum(v) ** 2 < 72
assert all(any(i in S for S in T) for i in J)
r = red([[int(i in S) for i in J] for S in T], 3)
assert r == 26
# Traversal using intersections of size one or two.
seen = set(T[0])
remaining = set(T[1:])
for _ in J:
    for S in list(remaining):
        if set(S) & seen:
            seen.update(S)
            remaining.remove(S)
assert len(seen) == 27 and not remaining
print(len(T), "triples, rank", r, "over F3, connected intersection graph")
