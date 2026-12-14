"""Independent E8 end comparison checks, standard Python only.

Use doubled Euclidean coordinates, perpendicular alternation transported
by a reflection word, explicit second-layer alphabets and polynomial
identities on interpolation grids. No Demazure or symbolic algebra.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import prod, comb


def combine(a, b, t=1):
    return tuple(x + t * y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def div(a, b):
    x, y = divmod(a, b)
    assert not y
    return x


def sign(x):
    assert x
    return 1 if x > 0 else -1


U = [tuple(2 * int(i == j) for i in range(8)) for j in range(8)]
L = [
    (1, -1, -1, -1, -1, -1, -1, 1),
    combine(U[0], U[1]),
    *[combine(U[j + 1], U[j], -1) for j in range(6)],
]
roots = {
    tuple(a * x + b * y for x, y in zip(u, v))
    for u, v in combinations(U, 2)
    for a, b in product((-1, 1), repeat=2)
}
roots |= {v for v in product((-1, 1), repeat=8) if prod(v) == 1}
eta = combine(U[7], U[6])
delta = combine(U[7], U[6], -1)
D6 = {r for r in roots if not r[6] and not r[7]}
D7 = {r for r in roots if not r[7]}
E7 = {r for r in roots if not dot(r, eta)}
assert tuple(map(len, (roots, E7, D7, D6))) == (240, 126, 84, 60)


def reflect(x, a):
    return combine(x, a, -div(dot(x, a), 4))


def fixed():
    # Differences of even sign changes on half-roots generate D6.
    diffs = {
        tuple(x if i in pair else 0 for i, x in enumerate(r))
        for r in roots
        if abs(r[0]) == 1
        for pair in combinations(range(6), 2)
    }
    assert {tuple(2 * x for x in r) for r in diffs} == D6
    for i, r in enumerate(L):
        assert (div(r[7] + r[6], 2), div(r[7] - r[6], 2)) == (
            int(i == 7),
            int(i == 0) - int(i == 7),
        )
    assert reflect(eta, delta) == eta
    assert reflect(delta, delta) == tuple(-a for a in delta)
    # Unchanged angular edges join opposite retained vertices.
    g = [
        combine(U[0], U[1]),
        combine(U[0], U[2]),
        combine(U[2], U[1], -1),
        tuple(-x for x in combine(U[0], U[1])),
    ]
    for path, poly in (
        (g, E7),
        (
            [U[0], U[1], tuple(-x for x in U[0])],
            [tuple(a * x for x in v) for v in U[:7] for a in (1, -1)],
        ),
    ):
        assert all(not dot(r, delta) and r[7] == 0 and r[6] == 0 for r in path)
        assert path[0] == tuple(-x for x in path[-1])
        for a, b in zip(path, path[1:]):
            c = combine(a, b)
            assert combine(a, b, -1) in D6
            assert {r for r in poly if dot(r, c) == max(dot(z, c) for z in poly)} == {
                a,
                b,
            }
    print("PASS E8 lattice, real structure and opposite edges")


def alternation():
    rho = (0, 2, 4, 6, 8, 10, -17, 17)
    height = lambda r: div(dot(r, rho), 4)
    k = lambda r: div(dot(r, delta), 4)
    assert [height(z) for z in L[:7]] == [1] * 7
    assert all(dot(z, eta) == 0 for z in L[:7])
    assert height(delta) == 17
    perp = [r for r in D6 if height(r) > 0]
    # Transport theta and its perpendicular alternant by the same word.
    queue = [delta]
    reps = {delta: (1, perp)}
    for r in queue:
        parity, W = reps[r]
        for a in L[:7]:
            t = reflect(r, a)
            if t not in reps:
                queue.append(t)
                reps[t] = -parity, [reflect(v, a) for v in W]
    assert set(queue) == E7
    data = []
    for r, (parity, W) in reps.items():
        if height(r) < 0:
            continue
        assert height(r) > 0 and all(dot(v, r) == 0 for v in W)
        coeff = parity * prod(sign(height(w)) for w in W)
        assert coeff == (-1) ** (height(r) - 1)
        data.append((k(r), height(r), [(height(w), k(w)) for w in W], parity))
    assert Counter(a for a, b, L1, par in data) == {0: 30, 1: 32, 2: 1}
    assert max(h for a, h, L1, par in data if a == 0) == 9
    assert max(h for a, h, L1, par in data if a == 1) == 16
    assert max(1 + sum(b != 0 for h, b in W) for a, j, W, par in data) <= 18
    for sign_class in (0, 1):
        slopes = []
        for l in range(19):
            p = 2 * l + sign_class
            terms = Counter()
            for a, j, W, par in data:
                n = j + a * p
                terms[n] += (-1) ** (n - 1) * par * prod(t + b * p for t, b in W)
            co = [sign(v) for n, v in sorted(terms.items()) if v]
            assert sum(a != b for a, b in zip(co, co[1:])) <= 2
            slopes.append(sum(n * v for n, v in terms.items()))
        # Newton coefficients in l certify positivity for each parity.
        while slopes:
            assert slopes[0] >= 0 and (len(slopes) < 19 or slopes[0] > 0)
            slopes = [b - a for a, b in zip(slopes, slopes[1:])]
    print("PASS E7 independently transported signs and positive pin derivatives")


def d7():
    # Coefficient identity after multiplying the radial equation by y-1.
    def C(d, j):
        return comb(d - abs(j) + 11, 11)

    def T(d, j):
        return 2 * comb(d - abs(j) + 12, 13)

    # Each expression is polynomial in (j,k=d-j+1) on j>=1,k>=0,
    # degree at most 13 in each. Inversion gives the other half.
    for j, k in product(range(1, 15), range(14)):
        d = j + k - 1
        v = ((j - 1) ** 2 + 12 * (j - 1) - d * (d + 12)) * C(d, j - 1) + 66 * T(
            d, j - 1
        )
        w = (-j * j + 12 * j + d * (d + 12)) * C(d, j) - 66 * T(d, j)
        assert v + w == 0
    assert (T(1, 0), T(5, 4), T(5, -4)) == (2, 2, 2)
    print("PASS D7 harmonic moments and radial coefficients")


def dimensions(W):
    return len(W), div(sum(v[0] ** 2 for v in W), 4)


def layers():
    first = [r for r in roots if r[7] == 1]
    second = [r for r in roots if r[7] == 2]
    assert dimensions(first) == (64, 16) and dimensions(second) == (14, 2)
    full = [combine(a, b) for a, b in combinations_with_replacement(first, 2)] + second
    vec = [tuple(a * x for x in r) for a in (-1, 1) for r in U[:7]]
    ext = [tuple(map(sum, zip(*choice))) for choice in combinations(vec, 7)]
    for j in (-2, 0, 2):
        raw = dimensions([v for v in full if v[6] == j])
        assert raw == ((1036, 514) if j == 0 else (529, 272))
        remove = dimensions([v for v in ext if v[6] == j])
        residual = tuple(u - div(v, 2) for u, v in zip(raw, remove))
        assert residual == ((244, 94) if j == 0 else (67, 20))
    # The D6 root projections for the two active end letters.
    assert dimensions([r for r in roots if r[7] == 1 and r[6] == -1]) == (32, 8)
    assert dimensions([r for r in roots if r[7] == 0 and r[6] == 2]) == (12, 2)
    first = [r for r in roots if dot(r, eta) == 4]
    assert len(first) == 56
    for j in (-1, 0, 1):
        assert dimensions([r for r in first if dot(r, delta) == 4 * j]) == (
            (32, 8) if j == 0 else (12, 2)
        )
    q1 = Counter(div(dot(r, delta), 4) for r in E7)
    q1[0] += 8
    q2 = Counter(
        div(dot(combine(a, b), delta), 4)
        for a, b in combinations_with_replacement(first, 2)
    )
    q2[0] += 1
    assert q1 == {0: 68, 1: 32, -1: 32, 2: 1, -2: 1}
    assert q2[1] == q2[-1] == 384 and q2[2] == q2[-2] == 78
    print("PASS E8 spin and root alphabets, exterior subtraction")


def diagonal():
    # Raw plane Hessian in the two independent letters at z=-x+u x^2.
    # Recheck the quadratic determinant term by Cauchy-Binet.
    for d, b, t0, t1 in ((1, 67, 20, 94), *[(j, 529, 272, 514) for j in range(2, 10)]):
        P = 2 * d
        A = 2 * P

        def det(u):
            terms = [
                (P, P, 1, 0),
                (P - 1, P, 32, 1),
                (P, P - 1, -32, 1),
                (P, P - 1, 32 * u, 2),
                (P - 2, P, b, 2),
                (P, P - 2, b, 2),
            ]
            return sum(
                (a * g - c * f) ** 2 * m * n
                for (a, c, m, i), (f, g, n, j) in combinations(terms, 2)
                if i + j == 2
            )

        assert det(1) - det(0) == 32 * P * P
        u = Q(-det(0), det(1) - det(0))
        assert u == 128 * Q(A - 1, A) ** 2 - Q(b, 4)
        assert 8 * u + 2 * t0 - t1 == (
            388 if d == 1 else 1024 * Q(A - 1, A) ** 2 - 1028
        )
    print("PASS diagonal determinant by Cauchy-Binet")


if __name__ == "__main__":
    fixed()
    alternation()
    d7()
    layers()
    diagonal()
