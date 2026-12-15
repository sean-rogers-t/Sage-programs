"""Independent small-order obstruction for E8_ALL_CONTACT.md (stdlib)."""
from itertools import combinations, product
from fractions import Fraction

I = set(range(1, 9))
edges = [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8)]
adj = {i: {a + b - i for a, b in edges if i in (a, b)} for i in I}


def blocks(c):
    c = set(c)
    while c:
        start = c.pop()
        done = {start}
        todo = [start]
        while todo:
            new = adj[todo.pop()] & c
            done.update(new)
            c -= new
            todo.extend(new)
        yield done


def fmt(c):
    return "".join(map(str, sorted(c)))


# Invert the Cartan matrix by row elimination.
g = {
    i: [Fraction(2 * (i == j) - int(j in adj[i])) for j in sorted(I)]
    + [Fraction(i == j) for j in sorted(I)]
    for i in I
}
for i in sorted(I):
    p = g[i][i - 1]
    assert p > 0
    g[i] = [x / p for x in g[i]]
    for j in I - {i}:
        t = g[j][i - 1]
        g[j] = [x - t * y for x, y in zip(g[j], g[i])]


def loss(S, paid, owed):
    # Strictly positive loss on all positive labels.
    arr = [sum(g[i][j + 7] for i in owed) - sum(g[i][j + 7] for i in paid) for j in S]
    return min(arr) >= 0 and max(arr) > 0


pairs = []
triple = []
candidates = 0
for placement in product(range(4), repeat=8):
    C, B, M, A = ({i for i in I if placement[i - 1] == j} for j in range(4))
    S = M | A
    if len(S) < 2 or not M or not B or not C:
        continue
    candidates += 1
    if loss(S, B, M):
        continue
    D = list(blocks(C))
    incidences = {i: [b for b in D if b & adj[i]] for i in M}

    def branched(b):
        return any(len(adj[k] & b) == 3 for k in b)

    if any(len(L) < 3 and not any(branched(b) for b in L) for L in incidences.values()):
        continue
    if any(any(branched(b) for b in L) for L in incidences.values()):
        assert len(M) == 1 and len(incidences[next(iter(M))]) == 1
        b = incidences[next(iter(M))][0]
        assert 4 <= len(b) <= 5
        pairs.append((fmt(S), fmt(M), fmt(C), fmt(B)))
        continue
    assert M == {4}
    triple.append((fmt(S), fmt(C), fmt(B)))
    if S == {1, 4}:
        assert B in ({6, 7, 8}, {6, 7}) and loss(S, {6}, M)
    elif S == {4, 7}:
        assert B == {1, 6, 8} and adj[7] <= B
    elif S == {4, 8} or S == {1, 4, 8}:
        assert B in ({1, 6, 7}, {6, 7}) and adj[8] <= B and loss(S, B - {7}, M)
    else:
        raise AssertionError(placement)
print(candidates, "placements before the budget")
print(len(pairs), "single D4 or D5 factors", sorted(pairs))
print(len(triple), "triple cancellations", sorted(triple))
