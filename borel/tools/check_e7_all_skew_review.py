"""Independent E7 skew tensor and first-layer checks for E7_ALL_SKEW_REVIEW.

Eight-letter coordinates and exact bordered determinants.
The script uses SymPy and no other project checkers.
"""

from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt, prod

from sympy import Matrix, eye, ones


E = range(8)
I = range(7)
basis = eye(8)
simple = [basis.col(j) - basis.col(j + 1) for j in range(6)]
simple.insert(1, Matrix((-1, -1, -1, 1, 1, 1, 1, -1)) / 2)
roots4 = {tuple(4 * (basis.col(i) - basis.col(j))) for i, j in permutations(E, 2)}
roots4.update(tuple(2 if i in S else -2 for i in E) for S in combinations(E, 4))
R = Matrix.hstack(*simple)
Y = (R.T * R).inv()
J = R * Y
pos = [J.T * Matrix(r) / 4 for r in roots4 if min(J.T * Matrix(r)) >= 0]
assert len(roots4) == 126 and len(pos) == 63
assert all(t.is_integer for r in pos for t in r)


def plusminus(points):
    return {tuple(c * v for v in t) for t in points for c in (-1, 1)}


v7 = plusminus(tuple(3 if i in S else -1 for i in E) for S in combinations(E, 2))
v2 = plusminus(tuple(7 if j == i else -1 for j in E) for i in E)
v2 |= plusminus(tuple(5 if j == i else -3 if j in S else 1 for j in E)
                for i in E for S in combinations(set(E) - {i}, 3))
zero = (0,) * 8
v1 = Counter({r: 1 for r in roots4})
v1[zero] = 7
v6 = Counter(tuple(a + b for a, b in zip(u, v)) for u, v in combinations(v7, 2))
v6[zero] -= 1
chars = {1: v1, 2: Counter(v2) + Counter({r: 6 for r in v7}), 6: v6, 7: Counter(v7)}


def small_weights():
    # Check the extremal orbit for the 912, using only permutation
    # reflections and a half-sum reflection, which generate W.
    dominant = set()
    for v in v2 | v7:
        w = Matrix(v)
        a = simple[1]
        z = tuple(w - w.dot(a) * a)
        assert z in (v2 if v in v2 else v7)
        if min(R.T * w) >= 0:
            dominant.add(v)
    assert dominant == {tuple(4 * J.col(k - 1)) for k in (2, 7)}
    assert len(v2) == 576 and len(v7) == 56
    for index, char in chars.items():
        assert sum(char.values()) == prod(1 + r[index - 1] / sum(r) for r in pos)
        assert char[tuple(4 * J.col(index - 1))] == 1
        print("Highest label", index, "dimension", sum(char.values()), "multiplicities", sorted(Counter(char.values()).items()))
    # Dominant candidates below omega_2, obtained from the simple
    # coordinates rather than successive weight strings.
    high = Y[:, 1]
    possible = set()
    for labels in product(*(range(1 + min(high[j] // Y[j, k] for j in I)) for k in I)):
        t = high - Y * Matrix(labels)
        if min(t) >= 0 and all(x.is_integer for x in t):
            possible.add(labels)
    assert possible == {tuple(eye(7).col(j)) for j in (1, 6)}


def moment(rows):
    # Unscaled integer sums in the eight-coordinate model.
    h = [0] * 8
    B = [[0] * 8 for i in E]
    for w, m in rows:
        for i in E:
            u = m * int(w[i])
            h[i] += u
            for j in E:
                B[i][j] += u * int(w[j])
    return Matrix(h), Matrix(B)


def dot(x, y):
    return sum(int(a) * int(b) for a, b in zip(x, y))


def test(h, B):
    assert sum(h) == 0 and B * ones(8, 1) == 0 * h
    V = Matrix.hstack(ones(8, 1), *[moment((w, dot(w, h)**d) for w in v7)[0] for d in [1, 5, 7, 9, 11]])
    A = moment((w, dot(w, h)**4) for w in v7)[1]
    W = A * B - B * A
    P = Matrix.vstack(Matrix.hstack(W, V), Matrix.hstack(-V.T, 0 * eye(6)))
    assert P + P.T == 0 * eye(14)
    d = int(P.det(method="domain-ge"))
    assert d > 0 and isqrt(d)**2 == d
    print("Bordered determinant", d.bit_length(), d % 10007, d % 10009)


def tensors():
    r = basis.col(0) - basis.col(1)
    s = basis.col(2) - basis.col(3)
    h = Matrix((1, 1, 3, 3, 5, 7, 11, -31))
    assert h.dot(r) == h.dot(s) == 0
    test(h, r * s.T + s * r.T)
    scale = (0, 1, 2, 4, 7, 11, 16, 22)
    for index, char in chars.items():
        least = min(dot(v, scale) for v in char)
        h, B = moment((w, c * 2**(dot(w, scale) - least)) for w, c in char.items())
        print("Label", index, "least exponent", least)
        test(h, B)


# Retained nodes, first and second root in simple coordinates.
templates = [
    ("1", "1011000", "1111100"),
    ("15", "1011110", "1112211"),
    ("6", "1011110", "0111110"),
    ("7", "1123211", "1111111"),
    ("3", "1122211", "1122110"),
    ("5", "1112211", "0112210"),
    ("1", "1112111", "1111110"),
    ("7", "1112111", "0111111"),
    ("4", "1112110", "0112100"),
    ("2", "0111111", "0101110"),
    ("27", "0111100", "1111111"),
]
cartan = [[int(simple[i].dot(simple[j])) for j in I] for i in I]
nb = [{j for j in I if cartan[i][j] == -1} for i in I]
positive = [tuple(map(int, r)) for r in pos]
U = [tuple(int(k == j) for j in I) for k in I]


def verify_walls():
    for t, r, s in templates:
        rows = [tuple(map(int, u)) for u in [r, s]]
        r, s = rows
        assert r in positive and s in positive and (R * Matrix(r)).dot(R * Matrix(s)) == 0
        i = int(t[0]) - 1
        assert r[i] > 0 and dot(cartan[i], r) == dot(cartan[i], s) == 1
        if len(t) == 2:
            j = int(t[1]) - 1
            assert i != j and j not in nb[i] and s[j] > r[j]
            assert dot(cartan[j], r) == 0 and dot(cartan[j], s) == 1


def applies(S, row):
    t, r, s = row
    X = {int(i) - 1 for i in t}
    R0 = set(I) - S - set.union(*(nb[i] for i in X))
    if not X <= S:
        return False
    d = 2 if len(S) == 1 and min(S) in {0, 1, 5, 6} else 1
    if d * sum(int(r[i]) for i in S) < 2:
        return False
    if len(t) == 1:
        return all(r[i] == s[i] for i in set(I) - R0)
    return (not (set.intersection(*(nb[i] for i in X)) - S)
            and all(r[i] <= s[i] for i in S)
            and sum(int(s[i]) - int(r[i]) for i in S) >= 2)


def shell(X, S):
    R0 = set(I) - S - set.union(*(nb[i] for i in X))
    D = set(I) - R0 - X
    assert D
    assert all(len(nb[k] & X) == 1 for k in D - S)
    RR = [r for r in positive if all(r[j] == 0 for j in set(I) - R0)]
    span = []
    for k in D:
        # Find every root contributing to the linear denominator term.
        actual = {r for r in positive if all(r[j] == int(j == k) for j in D)}
        orbit = [U[k]]
        for v in orbit:
            for j in R0:
                v1 = tuple(r - int(j == i) * dot(cartan[j], v) for i, r in enumerate(v))
                if v1 not in orbit:
                    orbit.append(v1)
        assert prod(1 - Matrix(cartan[k]).dot(Matrix(r)) / sum(r) for r in RR) == len(orbit)
        predicted = set()
        for v in orbit:
            for subset in product([0, 1], repeat=len(nb[k] & X)):
                y = list(v)
                for i, c in zip(sorted(nb[k] & X), subset):
                    y[i] = c
                predicted.add(tuple(y))
        assert predicted == actual
        span.extend(orbit)
    assert Matrix(list(span) + [U[i] for i in X]).rank() == 7
    return len(D)


def cover():
    verify_walls()
    counts = Counter()
    layers = 0
    for pattern in product((0, 1), repeat=7):
        S = {i for i in I if pattern[i]}
        if not S:
            continue
        index = next(i for i, row in enumerate(templates) if applies(S, row))
        counts[index] += 1
        layers += shell({int(i) - 1 for i in templates[index][0]}, S)
    print("Supports", sum(counts.values()), "first applicable template", [counts[i] for i in range(len(templates))])
    print("Verified root shells", layers)
    assert layers == 407 and sum(counts.values()) == 127


if __name__ == "__main__":
    small_weights()
    tensors()
    cover()
