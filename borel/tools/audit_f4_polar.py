"""Independent Euclidean F4 checks for F4_POLAR_REVIEW.md. Python 3, no Sage.

All weights are formal in the four n_i. No bound on any Dynkin label.
Rows and columns in this file are numbered from zero.
"""
from collections import Counter
from itertools import combinations, permutations, product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def transpose(matrix):
    return tuple(zip(*matrix))


def e(i):
    return tuple(int(j == i) for j in range(4))


def linear(*args):
    return tuple(sum(c*r[j] for c, r in args) for j in range(4))


def exact(x, d):
    assert x % d == 0
    return x // d


def euclidean_group():
    """Twice each Euclidean Weyl matrix, with no Coxeter-word traversal."""
    signs = list(product((-1, 1), repeat=4))
    for indices in permutations(range(4)):
        for s in signs:
            yield tuple(linear((2*c, e(i))) for c, i in zip(s, indices))
    for rows in combinations(signs, 4):
        if all(dot(x, y) == 0 for x, y in combinations(rows, 2)):
            yield from permutations(rows)


WEIGHT2 = ((2, 2, 0, 0), (4, 2, 2, 0), (3, 1, 1, 1), (2, 0, 0, 0))
COROOT = ((0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 2), (1, -1, -1, -1))
TO_SIMPLE = ((1, 1, 0, 0), (2, 1, 1, 0), (3, 1, 1, 1), (2, 0, 0, 0))


def root_data():
    roots2 = set(permutations((2, 0, 0, 0)))
    roots2 |= {tuple(-z for z in r) for r in roots2}
    roots2 |= set(product((-1, 1), repeat=4))
    for a, b in product((-2, 2), repeat=2):
        roots2 |= set(permutations((a, b, 0, 0)))
    assert len(roots2) == 48
    assert all(any(not dot(r, z) and not dot(t, z) for z in roots2)
               for r, t in combinations(roots2, 2))
    assert all(tuple(exact(dot(w, c), 2) for c in COROOT) == e(i)
               for i, w in enumerate(WEIGHT2))
    weights = tuple(tuple(exact(dot(w, s), 2) for w in WEIGHT2)
                    for s in TO_SIMPLE)
    assert weights == ((2, 3, 2, 1), (3, 6, 4, 2), (4, 8, 6, 3), (2, 4, 3, 2))
    matrices = set(euclidean_group())
    assert len(matrices) == 1152
    data = []
    for m in matrices:
        assert all(tuple(exact(dot(row, r), 2) for row in m) in roots2
                   for r in roots2)
        w4 = tuple(tuple(dot(row, w) for row in m) for w in WEIGHT2)
        labels = tuple(tuple(exact(dot(c, x), 4) for x in w4) for c in COROOT)
        # Differences directly in simple root coordinates.
        deficit = tuple(tuple(a - exact(dot(s, x), 4)
                              for a, x in zip(old, w4))
                        for s, old in zip(TO_SIMPLE, weights))
        assert min(map(min, deficit)) >= 0
        assert all(min(r) >= 0 or max(r) <= 0 for r in labels)
        data.append((labels, deficit, w4))
    assert len({d for _, d, _ in data}) == 1152
    print("Euclidean Weyl set 1152, roots 48, all 1128 perpendicular tests passed")
    return data


def select(data, keep):
    return [(l, d, x) for l, d, x in data if all(min(l[i]) >= 0 for i in keep)]


def ordinary_planes(data):
    for a, b, j, h, c in ((0, 1, 2, 3, 1), (3, 2, 1, 0, 2)):
        for facet in (True, False):
            reps = select(data, (a, b, h) if facet else (a, b))
            assert len(reps) == (96 if facet else 192)
            first = Counter()
            for w, d, _ in reps:
                r = d[j]
                n = (w[a], w[b])
                assert all(g[i] % c == 0 for g in n for i in (j, h))
                if any(g[j] or g[h] for g in n):
                    assert r[j] > 0
                if any(g[h] for g in n):
                    assert r[h] > 0 and (facet or d[h][h] > 0)
                if r[j] == 1:
                    assert any(g[j] == g[h] == 0 for g in n)
                if r[h] == 1:
                    assert any(g[h] == 0 for g in n)
                if facet:
                    assert r[j] >= r[h]
                for shift in (0, 1):
                    through = linear((1, e(j)), (shift, e(h)))
                    if r == through and (facet or d[h] == linear((shift, e(h)))):
                        first[shift] += 1
                        assert n == (e(a), linear((1, e(b)), (c, through)))
                        if facet:
                            assert w[h] == linear((1, e(j)), (1-shift, e(h)))
            assert first == {0: 1, 1: 1}
    print("Ordinary A2 planes and facets: 576 checks, both orientations")


def signed_plane(data):
    reps = select(data, (1, 2))
    assert len(reps) == 144
    for j in (0, 3):
        first = []
        for w, d, _ in reps:
            assert w[2][0] % 2 == w[2][1] % 2 == 0
            if d[j] == (0,)*4:
                assert w[1][j] == w[2][j] == 0
            else:
                assert d[j][j] >= 1
            if d[j] == e(j):
                assert (w[1][j], w[2][j]) == (int(j == 0), int(j == 3))
                if not any(d[3-j]):
                    first.append(w[1:3])
        assert first == [(linear((1, e(1)), (int(j == 0), e(0))),
                          linear((1, e(2)), (int(j == 3), e(3))))]
    print("Signed B2 plane: 144 checks, both ends")


def signed_facets(data):
    for family, j, polar, lattice in (
        ("B3", 3, 2, (e(1), e(2), e(3))),
        ("C3", 0, 4, ((1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1))),
    ):
        # B3 frequencies doubled, C3 frequencies as given in text.
        reps = select(data, set(range(4)) - {j})
        assert len(reps) == 24
        types = Counter()
        strata = {k: [] for k in ('first', 'second', 'double')}
        for w, d, x in reps:
            cols = tuple(tuple(exact(dot(y, g), polar) for g in lattice)
                         for y in x)
            m = tuple(sorted(map(abs, cols[j])))
            types[m] += 1
            if j == 3:
                assert all(c % 2 == 0 for col in cols[:2] for c in col)
                assert len({c % 2 for c in cols[2]}) == 1
                first = ((2, 0, 0), (2, 2, 0), (1, 1, 1), (1, 1, 1))
            else:
                assert len({c % 2 for c in cols[1]}) == 1
                first = ((1, 1, 1), (1, 1, 1), (1, 1, 0), (1, 0, 0))
            parity = cols[2 if j == 3 else 1][-1] % 2
            if m == (1, 1, 1):
                strata['first' if parity else 'second'].append(d[j])
            else:
                assert parity == 1
                if m == (0, 0, 2):
                    strata['double'].append(d[j])
            if d[j] == e(j):
                assert cols == first
            if any(d[j]):
                assert d[j][j] >= 1
        assert sum(d[j] == e(j) for _, d, _ in reps) == 1
        assert types == {(0, 0, 0): 2, (0, 0, 2): 6, (1, 1, 1): 16}
        bounds = dict(first=e(j), second=linear((1, e(j)), (1, e(2 if j == 3 else 1))),
                      double=((0, 2, 2, 2) if j == 3 else (2, 2, 1, 0)))
        for key, bound in bounds.items():
            assert strata[key].count(bound) == 1
            assert all(all(a >= b for a, b in zip(v, bound)) for v in strata[key])
        print(f"{family} cosine and sine shifts: {bounds}")
        print(f"{family} facet: 24 parity tests, shifts {sorted(types.items())}")


if __name__ == "__main__":
    rows = root_data()
    ordinary_planes(rows)
    signed_plane(rows)
    signed_facets(rows)
