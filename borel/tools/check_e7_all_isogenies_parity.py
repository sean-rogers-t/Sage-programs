"""Checks for reflection transfer and the A2 boundary argument.

Only integer and rational arithmetic is used. The path test applies
each word to a formal vector of shifted labels via its seven columns.
"""

from fractions import Fraction
from itertools import combinations, product
from math import gcd

I = tuple(range(7))
EDGES = {(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3)}
C = tuple(
    tuple(2 * int(i == j) - int(tuple(sorted((i, j))) in EDGES) for j in I) for i in I
)
B = (0, 1, 0, 0, 1, 0, 1)
M = (
    (4, 4, 6, 8, 6, 4, 2),
    (4, 7, 8, 12, 9, 6, 3),
    (6, 8, 12, 16, 12, 8, 4),
    (8, 12, 16, 24, 18, 12, 6),
    (6, 9, 12, 18, 15, 10, 5),
    (4, 6, 8, 12, 10, 8, 4),
    (2, 3, 4, 6, 5, 4, 3),
)


def unit(i):
    return tuple(int(i == j) for j in I)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def choose():
    for mask in product(range(2), repeat=7):
        J = {i for i in I if mask[i]}
        if len(J) != len(I):
            yield J


def edge_set(J):
    return [e for e in EDGES if set(e) <= J]


def lattice():
    for i, j in product(I, I):
        assert dot(C[i], M[j]) == 2 * int(i == j)
        assert M[i][j] >= 2
    assert all(dot(row, B) % 2 == 0 for row in C)
    odd = {i for i in I if B[i]}
    assert edge_set(odd) == []
    for i in I:
        if B[i]:
            assert dot(C[i], B) == 2
            assert tuple(x % 2 for x in M[i]) == B
        else:
            assert all(x % 2 == 0 for x in M[i])
            assert tuple(x // 2 % 2 for x in M[i]) != B
    for i, j in combinations(I, 2):
        assert unit(i) != unit(j)
    triples = [J for J in choose() if odd <= J]
    isolated = [J for J in choose() if not edge_set(J)]
    single = [J for J in choose() if len(edge_set(J)) == 1]
    assert (len(triples), len(isolated), len(single)) == (15, 36, 37)
    print("three-node test", len(triples), "isolated", len(isolated), "A2", len(single))


def path(start, edge):
    queue = [[start]]
    seen = {start}
    for seq in queue:
        i = seq[-1]
        if i in edge:
            return tuple(seq[:-1])
        for j in I:
            if C[i][j] == -1 and j not in seen:
                queue.append(seq + [j])
                seen.add(j)
    raise AssertionError("unreachable edge")


def shifted_columns(seq):
    rows = [unit(i) for i in I]
    for i in seq:
        a = rows[i]
        for j in I:
            rows[j] = tuple(x - C[i][j] * y for x, y in zip(rows[j], a))
    return rows


def paths():
    bounds = []
    for edge in EDGES:
        for start in set(I) - set(edge):
            seq = path(start, edge)
            cumulative = [0] * 7
            n = [(0,) * 7 for _ in I]
            for i in seq:
                cumulative[i] += 1
                n[i] = tuple(cumulative)
                b = sum(M[i][x] for x in edge) - 2 * sum(cumulative)
                bounds.append(Fraction(b, 2))
            # Verify the simple-root coefficients n from the reflected labels.
            q = shifted_columns(seq)
            for i, j in product(I, I):
                assert q[i][j] == int(i == j) - sum(C[i][k] * n[k][j] for k in I)
            # Exactly one edge label receives the total added shift.
            assert sorted(tuple(q[x][i] - int(x == i) for i in I) for x in edge) == [
                (0,) * 7,
                tuple(cumulative),
            ]
    assert len(bounds) == 58 and min(bounds) == 2

    checks = 0
    for J in choose():
        e = edge_set(J)
        if len(e) != 1:
            continue
        edge = e[0]
        R = set(I) - J
        assert len(R) >= 2
        for start in set(I) - set(edge):
            seq = path(start, edge)
            assert seq[-1] in R and (seq[0] in R or seq[1] in R)
            q = shifted_columns(seq)
            assert all(min(q[i]) >= 0 and max(q[i]) > 0 for i in J)
            for i in set(seq) & J:
                assert seq[seq.index(i) + 1] in R
            checks += 1
    print("cost bounds", len(bounds), "minimum gap", min(bounds), "path tests", checks)


def remainder(a, b):
    a = list(map(Fraction, a))
    while a and a[-1] == 0:
        a.pop()
    while len(a) >= len(b):
        factor = a[-1] / b[-1]
        offset = len(a) - len(b)
        for i, c in enumerate(b):
            a[i + offset] -= factor * c
        while a and a[-1] == 0:
            a.pop()
    return a


def polynomial_controls():
    # Exact small controls on the numerator, including the ubiquitous
    # double factor at 1 which is removed in the character.
    count = 0
    for u, v in product(range(1, 13), repeat=2):
        a = [0] * (u + v + 1)
        a[0], a[v], a[u + v] = u, -(u + v), v
        b = [i * c for i, c in enumerate(a)][1:]
        a, b = list(map(Fraction, a)), list(map(Fraction, b))
        while b:
            a, b = b, remainder(a, b)
        g = gcd(u, v)
        assert [x / a[-1] for x in a] == [-1] + [0] * (g - 1) + [1]
        count += 1
    print("A2 multiple-root controls", count)


if __name__ == "__main__":
    lattice()
    paths()
    polynomial_controls()
    print("PASS E7 isogenies parity")
