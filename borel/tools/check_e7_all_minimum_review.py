"""Independent E7 degree lower bound on the simply connected torus.

Only sympy is required. Run python -B tools/check_e7_all_minimum_review.py.
"""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import isqrt

import sympy as sp

edges = ((0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6))
A = sp.Matrix(7, 7, lambda i, j: 2 * (i == j) - ((i, j) in edges or (j, i) in edges))
J = tuple(range(7))
N = {i: frozenset(j for j in J if A[i, j] < 0) for i in J}
limit = 33664


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def orbit(C, k):
    """Simple-root deficits of the fundamental-weight orbit via reflection."""
    n = C.rows
    rows = C.tolist()
    rows = [tuple(map(int, r)) for r in rows]
    zero = (0,) * n
    todo = [zero]
    D = {zero}
    while todo:
        y = todo.pop()
        for i in range(n):
            a = y[i] + int(i == k) - dot(y, rows[i])
            z = y[:i] + (a,) + y[i + 1 :]
            if z not in D:
                D.add(z)
                todo.append(z)
    return D


def stationary(C, k, m):
    """D6 half-spin on 2-torsion, E6 adjoint on 3-torsion.

    Use the central normalization of weights in the logarithmic derivatives.
    In D6 only differences enter the values of the character.
    """
    n = C.rows
    R = orbit(C, k)
    assert n == 6 and len(R) == {2: 32, 3: 72}[m]
    scale = 2 if m == 2 else 1
    top = scale * C.inv()[:, k]
    assert all(t.is_integer for t in top)
    top = tuple(map(int, top))
    W = Counter(R)
    if m == 3:
        W[top] += n
    # Scaled weights to use in the first two moments.
    V = [tuple(top[i] - scale * r[i] for i in range(n)) for r in W]
    result = Counter()
    for x in product(range(m), repeat=n):
        shift = 0 if m == 2 else dot(x, top)
        evaluation = [(dot(x, r) - shift) % m for r in W]
        G = [[j for j, z in enumerate(evaluation) if z == a] for a in range(m)]
        # For prime m a sum of powers is zero iff all coefficient sums agree.
        if any(len({sum(V[j][i] for j in g) for g in G}) > 1 for i in range(n)):
            continue
        char = [
            sum(w for w, z in zip(W.values(), evaluation) if z == a) for a in range(m)
        ]
        if len(set(char)) == 1:
            continue
        assert m == 2 or char[1] == char[2]

        def moment(g):
            return sp.Matrix(n, n, lambda i, j: sum(V[t][i] * V[t][j] for t in g))

        if m == 3:
            assert moment(G[1]) == moment(G[2])
        H = moment(G[0]) - moment(G[1])
        val = char[0] - char[1]
        if m == 3 and val == -3:
            assert H * C == -3 * sp.eye(n)
        determinant = int(H.det())
        if determinant:
            result[val, determinant] += 1
    print("stationary", {2: "D6", 3: "E6"}[m], sorted(result.items()))
    return result


def weights(n, p):
    """Semistandard tableaux of shape (p+1,1)."""
    T = Counter()
    for row in combinations_with_replacement(range(n), p + 1):
        for b in range(row[0] + 1, n):
            T[tuple(row.count(i) + int(i == b) for i in range(n))] += 1
    return T


def axial(n, p):
    x = sp.Symbol("x")
    W = weights(n, p)
    h = sum(v * x ** w[0] for w, v in W.items())
    b = sum(v * (w[1] - w[2]) ** 2 * x ** w[0] for w, v in W.items())
    F = n * x * sp.diff(h, x) - (p + 2) * h
    assert F.subs(x, 1) == 0 and sp.degree(F, x) == p + 1
    assert sp.degree(sp.gcd(F, sp.diff(F, x) * h * b * x), x) == 0
    if n == 5:
        print("A4 axial", p, sp.factor(F))


def small_checks():
    # A4 coordinate log Hessian on the two-value tuple.
    z = sp.Matrix([1, 1, 1, -2, -2])
    W = weights(5, 0)
    values = {u: v * sp.prod(x**k for x, k in zip(z, u)) for u, v in W.items()}
    assert sum(values.values()) == -5
    assert all(sum(t * u[i] for u, t in values.items()) == -2 for i in range(5))
    H = sp.Matrix(5, 5, lambda i, j: sum(t * u[i] * u[j] for u, t in values.items()))
    assert H.eigenvals() == {-3: 2, -6: 1, 6: 1, -4: 1}
    # Extra controls for A2, A3, A6 used in the companion proof.
    x = sp.Symbol("x")
    vals = {u: v * x ** (u[1] + 2 * u[2]) for u, v in weights(3, 1).items()}
    reduce = lambda p: sp.rem(p, x * x + x + 1, x)
    assert reduce(sum(vals.values())) == -1
    assert all(reduce(sum(t * u[i] for u, t in vals.items())) == -1 for i in range(3))
    assert sp.Matrix(
        3, 3, lambda i, j: reduce(sum(t * u[i] * u[j] for u, t in vals.items()))
    ) == -3 * sp.eye(3)
    axial(4, 1)
    for n, p in product((5, 7), (1, 2, 3)):
        axial(n, p)


def chains(S):
    """All simple paths of lengths 4 and 5, in both orientations, in nodes."""
    todo = [(i,) for i in S]
    while todo:
        p = todo.pop()
        if len(p) >= 4:
            yield p
        if len(p) < 5:
            todo.extend(p + (i,) for i in (N[p[-1]] & S) - set(p))


def usable(S, d):
    reached = set(i for i in S if d[i])
    for _ in range(len(S)):
        reached |= S & set().union(*(N[i] for i in reached))
    return reached == S


def chain(d):
    if d[0] >= 2 and not any(d[1:]):
        return 2 ** len(d)
    if d == (0, 1, 0, 0):
        return 11
    if d[1:] == (1, 0, 0) and d[0] in (1, 2, 3):
        return 1 + 5 * d[0]
    return 1


def candidates():
    G = 2 * A.inv()
    assert all(x.is_integer for x in G)
    heights = [tuple(map(int, row)) for row in G.tolist()]
    O = [len(orbit(A, k)) for k in J]
    assert O == [126, 576, 2016, 10080, 4032, 756, 56]
    print("facet orbit sizes", O)
    S = [frozenset(J) - {j} for j in J]
    paths = [list(chains(T)) for T in S]
    simple = [tuple(int(i == j) for j in J) for i in J]
    facets = lambda d: [(j, O[j] * dot(heights[j], d)) for j in J if usable(S[j], d)]
    c = tuple(sum(a for j, a in facets(d)) for d in simple)
    assert c == (2416, 672, 5588, 8256, 6220, 4184, 1980)
    print("ellipsoid coefficients", c)
    ellipsoid = 0
    by_rank_one = 0
    results = []
    for d in product(*(range(isqrt(limit // coeff) + 1) for coeff in c)):
        b = sum(t * t * coeff for t, coeff in zip(d, c))
        if not 0 < b <= limit:
            continue
        ellipsoid += 1
        F = facets(d)
        one = {j: max(d[i] for i in S[j]) for j, a in F}
        basic = sum(a * one[j] for j, a in F)
        assert basic >= b
        by_rank_one += int(basic <= limit)
        total = sum(
            a * max([one[j]] + [chain(tuple(d[i] for i in p)) for p in paths[j]])
            for j, a in F
        )
        results.append((total, d))
    rows = sorted(results)
    assert (ellipsoid, by_rank_one) == (1022, 53)
    assert rows[:3] == [(672, simple[1]), (1980, simple[6]), (2416, simple[0])]
    assert rows[3][0] == 35848 > limit
    assert facets(simple[1]) == [(0, 504), (6, 168)]
    print("ellipsoid and rank-one survivors", ellipsoid, by_rank_one)
    print("four smallest chain bounds within ellipsoid", rows[:4])


def main():
    candidates()
    small_checks()
    half_spin = stationary(A[1:, 1:], 0, 2)
    adjoint = stationary(A[:6, :6], 1, 3)
    assert half_spin == {
        (32, 32**6 // 4): 1,
        (8, -(2**23)): 10,
        (-8, -(2**23)): 6,
    }
    assert adjoint == {(78, 24**6 // 3): 1, (6, 62208): 90, (-3, 243): 80}
    low = 504 * sum(half_spin.values()) + 168 * sum(adjoint.values())
    assert low == 37296 > limit
    print("omega2 bound", low, "PASS")


if __name__ == "__main__":
    main()
