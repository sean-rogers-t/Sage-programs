"""Finite support and interpolation checks for E7_ALL_MARKING_PATHS.

No subgroup database or other project scripts are used.
"""

from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt, prod

from sympy import Matrix, symbols


def proper():
    I = range(7)
    edges = [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (2, 4)]
    C = Matrix(7, 7, lambda i, j: 2*int(i == j) - int(tuple(sorted((i + 1, j + 1))) in edges))
    roots = [tuple(int(i == 0) for i in I)]
    for r in roots:
        for i, z in enumerate(C * Matrix(r)):
            u = tuple(t - z * int(i == j) for j, t in enumerate(r))
            if u not in roots:
                roots.append(u)
    assert len(roots) == 126
    roots = [r for r in roots if min(r) >= 0]
    labels = [C * Matrix(r) for r in roots]
    assert len(roots) == 63
    counts = Counter()
    for mask in product([0, 1], repeat=7):
        rank = sum(mask)
        if not 0 < rank < 7:
            continue
        K = {j for j in I if mask[j]}
        if any(all(l[j] == 0 for j in K) for l in labels):
            continue
        size = sum(all(r[j] == 0 for j in set(I) - K) for r in roots)
        counts[rank, size] += 1
        if size > 21:
            assert K == set(range(6))
    assert counts == {(5, 6): 1, (5, 7): 3, (5, 11): 5,
                      (6, 10): 1, (6, 13): 1, (6, 16): 1, (6, 21): 2, (6, 36): 1}
    print("Parabolics with no perpendicular root", sorted(counts.items()))


def full_rank():
    types = [(f"A{i}", i, i + 1) for i in range(1, 8)]
    types += [(f"D{i}", i, 4) for i in range(4, 8)] + [("E6", 6, 3)]

    def diagrams(r, lo=0):
        if not r:
            yield ()
        for j in range(lo, len(types)):
            if types[j][1] <= r:
                for stack in diagrams(r - types[j][1], j):
                    yield (types[j],) + stack

    survivors = {}
    for row in diagrams(7):
        det = prod(w[2] for w in row)
        if det == 2 * isqrt(det // 2)**2:
            survivors["".join(w[0] for w in row)] = det
    assert survivors == {"A1"*7: 128, "A1"*3 + "A2"*2: 72, "A1"*3 + "D4": 32,
                         "A1A3A3": 32, "A1D6": 8, "A2A5": 18, "A7": 8}
    print("Full rank determinant test", survivors)


def glue():
    # All candidate even overlattices of A1^7 of index 8.
    words = {v for v in range(128) if v.bit_count() == 4}
    spaces = set()
    for a, b, c in combinations(words, 3):
        h = frozenset((a, b, c, a ^ b, b ^ c, a ^ c, a ^ b ^ c))
        if len(h) == 7 and h <= words:
            spaces.add(h)
            cols = {tuple((z >> i) & 1 for z in (a, b, c)) for i in range(7)}
            assert len(cols) == 7 and (0, 0, 0) not in cols
    assert len(spaces) == 30
    group = 0
    for g in permutations(range(7)):
        h = next(iter(spaces))
        if all(sum(((v >> i) & 1) << g[i] for i in range(7)) in h for v in h):
            group += 1
            assert sum(g[i] > g[j] for i, j in combinations(range(7), 2)) % 2 == 0
    assert group == 168
    # D4 discriminant plus three A1 components. The coordinates
    # 0,1,2,3 identify its first factor with a binary two-space.
    isotropic = [4 * v + w for v in range(8) for w in range(4)
                 if v.bit_count() + 2 * int(bool(w)) == 4]
    graphs = {frozenset((x, y, x ^ y)) for x, y in combinations(isotropic, 2) if x ^ y in isotropic}
    assert len(graphs) == 6
    assert all({x % 4 for x in G} == {1, 2, 3} and {x // 4 for x in G} == {3, 5, 6} for G in graphs)
    print("Isotropic glue spaces", len(spaces), "and", len(graphs))


def quadratics():
    r, l, p, q, z = symbols("r l p q z")
    v = [p, q]
    for j in range(6):
        v.append(r * v[-1] + l * v[-2])
    k = p * v[2] - q**2
    assert (v[5] * v[7] - v[6]**2 - k * (-l)**5).expand() == 0
    assert (p * v[7] - q * v[6] - k * (r**5 + 4*r**3*l + 3*r*l**2)).expand() == 0
    for j in (3, 4):
        # When all earlier evaluations are powers and v[j] is unknown.
        L = [p * r**i for i in range(j)] + [q, z]
        D = Matrix([[L[u + t] for t in (0, j - 2, j - 1)] for u in range(3)]).det()
        assert (D + p * (q - p * r**j)**2).expand() == 0
    print("Hankel identities verified")


if __name__ == "__main__":
    proper()
    full_rank()
    glue()
    quadratics()
