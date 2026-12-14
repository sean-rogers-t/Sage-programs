"""E6 packet minimum, using a lower bound from connected chains only."""

from itertools import product, combinations

I = range(6)
ed = {(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)}
N = [{k for k in I if (j, k) in ed or (k, j) in ed} for j in I]
C = [[2 * int(i == j) - int(j in N[i]) for i in I] for j in I]
dot = lambda v, w: sum(a * b for a, b in zip(v, w))
from math import factorial
from sympy import Matrix

G = (3 * Matrix(C).inv()).tolist()
G = [list(map(int, r)) for r in G]


def comps(S):
    q = set(S)
    while q:
        a = q.pop()
        A = {a}
        for _ in range(6):
            A |= set().union(*(N[i] for i in A)) & q
        q -= A
        yield A


def sz(S):
    a = 1
    for c in comps(S):
        n = len(c)
        a *= (
            factorial(n + 1)
            if max(len(N[i] & c) for i in c) <= 2
            else (1 << (n - 1)) * factorial(n)
        )
    return a


opp = lambda v: tuple(v[i] for i in (5, 1, 4, 3, 2, 0))


def deg(d, T):
    """One connected subdiagram of a facet. Use no branching cases."""
    l = len(T)
    if l < 2:
        return d[next(iter(T))] if T else 1
    if max(len(N[i] & T) for i in T) > 2:
        return 1
    S = [i for i in T if d[i]]
    if len(S) != 1:
        if len(S) == 2 and sum(d[i] for i in S) == 2 and S[0] in N[S[1]]:
            if l == 3:
                return 5
            if l == 2:
                return 3
        return 1
    i = S[0]
    a = d[i]
    if len(N[i] & T) == 1:
        return 1 + (2**l - 1) * (a - 1)

    if a == 1:
        return 4
    return 1


def ang(d, T):
    """Take the maximum over all connected subdiagrams."""
    return max(
        deg(d, c)
        for l in range(1, 1 + len(T))
        for R in combinations(T, l)
        for c in comps(R)
    )


def low(d):
    r = {i for i, j in enumerate(d) if j}
    q = 3 if (d[0] - d[2] + d[4] - d[5]) % 3 else 1
    D = []
    p = B = 0
    for j, H in enumerate(G):
        if not all(S & r for S in comps(set(I) - {j})):
            continue
        g = q * dot(H, d) // 3
        n = 51840 // sz(set(I) - {j})
        a = ang(d, set(I) - {j})
        p += a * n * g
        B += n * g
        D.append((j + 1, a, n * g))
    return p, B, D


def candidates(B=1080):
    # The three end facets alone bound these labels.
    u = tuple((27 * (G[0][i] + G[5][i]) + 72 * G[1][i]) // 3 for i in I)
    assert u == (126, 198, 225, 324, 225, 126)
    for d in product(*(range(B // a + 1) for a in u)):
        if dot(d, u) > B or d < opp(d) or not any(d):
            continue
        if sum(bool(i) for i in d) == 1 and (d[0] or d[1] or d[5]):
            continue
        yield d


def angular_checks():
    # Use exponent sums with multiplicities instead of taking derivatives.
    from collections import Counter
    from sympy import eye, ones, Rational as Q, I as imaginary, sqrt, simplify, prod

    def check(W, t):
        g = len(t)
        vals = {v: b * prod(x**j for x, j in zip(t, v)) for v, b in W.items()}
        h = simplify(sum(vals.values()))
        first = Matrix([sum(s * v[j] for v, s in vals.items()) for j in range(g)])
        assert h != 0 and simplify(first - first[0] * ones(g, 1)).is_zero_matrix
        B = sum((s * Matrix(v) * Matrix(v).T for v, s in vals.items()), 0 * eye(g))
        # At a stationary point the centered covariance on sum-zero suffices.
        L = eye(g)[:, :-1] - Matrix([0] * (g - 1) + [1]) * ones(1, g - 1)
        assert simplify((L.T * B * L).det()) != 0

    def powers(g, d):
        return product(range(d + 1), repeat=g)

    w = (-1 + imaginary * sqrt(3)) / 2
    check({v: 1 for v in powers(4, 1) if sum(v) == 2}, [1, 1, -1, -1])
    for g, t in [(3, [1, w, w**2]), (4, [1, 1, 1, Q(-8, 5)])]:
        W = Counter(
            tuple(a.count(i) for i in range(g))
            for a in product(range(g), repeat=3)
            if len(set(a)) > 1
        )
        assert all(m % 3 == 0 for m in W.values())
        check({v: m // 3 for v, m in W.items()}, t)


if __name__ == "__main__":
    angular_checks()
    rows = sorted((low(d)[0], d) for d in candidates())
    print("test set incl redundant labels", len(rows), "least lower bound", rows[0])
    assert rows[0][0] > 1080
    print("facet orbit sizes", [51840 // sz(set(I) - {i}) for i in I])
