"""Integral parabolic checks for F4_SINGLE_FACE_REVIEW.md. Native Python 3."""

from collections import deque
from itertools import combinations, product

# Bourbaki order. Cartan entry (i, j) = <alpha_j, alpha_i^vee>.
CARTAN = ((2, -1, 0, 0), (-1, 2, -1, 0), (0, -2, 2, -1), (0, 0, -1, 2))
NODES = range(4)


def basis(i):
    return tuple(int(i == j) for j in NODES)


def add(row, other, coefficient=1):
    return tuple(a + coefficient * b for a, b in zip(row, other))


def enumerate_weyl():
    """Return (w, deficit) with w acting on Dynkin columns and deficit in roots."""
    identity = tuple(basis(i) for i in NODES)
    zero = ((0, 0, 0, 0),) * 4
    queue = deque([(identity, zero)])
    result = {identity: zero}
    while queue:
        w, deficit = queue.popleft()
        for j in NODES:
            new = tuple(add(w[k], w[j], -CARTAN[k][j]) for k in NODES)
            change = tuple(add(deficit[k], w[j]) if k == j else deficit[k]
                           for k in NODES)
            if new in result:
                assert result[new] == change
            else:
                assert min(map(min, change)) >= 0
                queue.append((new, change))
                result[new] = change
    assert len(result) == 1152
    return result


def representatives(weyl, omitted):
    return [(w, d) for w, d in weyl.items()
            if all(min(w[j]) >= 0 for j in NODES if j not in omitted)]


def check_rank_two_planes():
    """Coordinates doubled. Every root plane is perpendicular to a root."""
    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    roots = [r for r in product(range(-2, 3), repeat=4) if dot(r, r) in (4, 8)]
    assert len(roots) == 48
    assert all(any(dot(a, r) == dot(b, r) == 0 for r in roots)
               for a, b in combinations(roots, 2))


def check_signed_plane(weyl):
    rows = representatives(weyl, {0, 3})
    assert len(rows) == 144
    for w, d in rows:
        # The new short label involves long labels only with even coefficients.
        assert all(w[2][j] % 2 == 0 for j in (0, 1))
        for j in (0, 3):
            if not any(d[j]):
                assert w[1][j] == w[2][j] == 0
            else:
                assert d[j][j] >= 1
                if d[j] == basis(j):
                    assert w[1][j] == int(j == 0) and w[2][j] == int(j == 3)
    for j in (0, 3):
        assert sum(d[j] == basis(j) and not any(d[3-j]) for _, d in rows) == 1
    print("B2 plane, 144 parabolic representatives checked")


def check_alternant(weyl, i, wall):
    # Local order a-b-i-h with A2 on a,b and the connector i.
    b = 3 - i
    a = 0 if b == 1 else 3
    h = 3 - a
    c = -CARTAN[b][i]
    rows = representatives(weyl, {i} if wall else {i, h})
    assert len(rows) == (96 if wall else 192)
    connector = basis(i)
    via_end = add(basis(i), basis(h))
    first, second = [], []
    for w, d in rows:
        assert all(w[k][j] % c == 0 for k in (a, b) for j in (i, h))
        r = d[i]
        if w[a][i] or w[b][i] or w[a][h] or w[b][h]:
            assert r[i] >= 1
        if w[a][h] or w[b][h]:
            assert r[h] >= 1
            if not wall:
                assert d[h][h] >= 1
        if r == connector and (wall or not any(d[h])):
            first.append(w)
        if r == via_end and (wall or d[h] == basis(h)):
            second.append(w)
        # Below twice the first visible gap, at most one A2 label
        # can carry a nontrivial phase contribution.
        if r[i] == 1:
            assert any(w[k][i] == w[k][h] == 0 for k in (a, b))
        if r[h] == 1:
            assert w[a][h] == 0 or w[b][h] == 0
        if wall:
            assert r[i] >= r[h]
    assert len(first) == len(second) == 1
    for w, extra in ((first[0], False), (second[0], True)):
        assert w[a] == basis(a)
        assert w[b] == add(basis(b), via_end if extra else connector, c)
        if wall:
            assert w[h] == (basis(i) if extra else via_end)
    print("A2 on", a+1, b+1, "facet" if wall else "plane",
          len(rows), "parabolic representatives checked")


def main():
    weyl = enumerate_weyl()
    check_rank_two_planes()
    check_signed_plane(weyl)
    for i in (1, 2):
        for wall in (True, False):
            check_alternant(weyl, i, wall)


if __name__ == "__main__":
    main()
