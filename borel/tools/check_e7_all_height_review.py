"""Two exact mixed-volume calculations for the E7 height audit.

Run python -B tools/check_e7_all_height_review.py from borel.
The slower second calculation visits all Weyl chambers, with integer arithmetic.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial, gcd

I = tuple(range(7))
edges = ((0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6))
adj = tuple(tuple(j for j in I if (i, j) in edges or (j, i) in edges) for i in I)
W = 2 * 6 * 8 * 10 * 12 * 14 * 18
theta = (2, 2, 3, 4, 3, 2, 1)
rho = (1,) * 7


def graph():
    assert tuple(2 * theta[i] - sum(theta[j] for j in adj[i]) for i in I) == (
        1,
        0,
        0,
        0,
        0,
        0,
        0,
    )
    leaves = {0, 1, 6}
    assert {i for i in I if len(adj[i]) == 1} == leaves

    def components(S):
        remaining = set(I) - set(S)
        parts = []
        while remaining:
            part = {remaining.pop()}
            while True:
                more = {u for v in part for u in adj[v]} & remaining
                if not more:
                    break
                part |= more
                remaining -= more
            parts.append(part)
        return parts

    def attachment(S, T):
        return [(i, j) for i in T for j in adj[i] if j in S]

    def common(S, T):
        return (
            max(len(T.intersection(adj[i])) for i in T) <= 2
            and len({i for i, j in attachment(S, T)}) == 1
            and all(len(T.intersection(adj[i])) <= 1 for i, j in attachment(S, T))
        )

    def simple(S):
        L = [attachment(S, T)[0][1] for T in components(S)]
        return len(set(L)) == len(L) and all(
            common(S, T) and len(attachment(S, T)) == 1 for T in components(S)
        )

    counts = {}
    for n in range(1, 8):
        for S in combinations(I, n):
            if n == 1:
                key = "ray"
            elif simple(S):
                key = "simple"
            elif n >= 3:
                key = "multi"
            elif S in edges:
                key = "adjacent"
            elif any(common(S, T) for T in components(S)):
                key = "chain"
            else:
                assert set(S) <= leaves
                key = "two leaves"
            counts[key] = counts.get(key, 0) + 1
    print("support routes", counts)
    assert counts == dict(
        ray=7, simple=17, multi=82, adjacent=6, chain=12, **{"two leaves": 3}
    )
    for i in I:
        for L in combinations(leaves - {i}, 2):
            assert len(components(L)) == 1 and i in components(L)[0]
            assert all(adj[k][0] not in L for k in L)


@lru_cache(None)
def root_coeffs(w, J):
    A = [
        [Fraction(2 if i == j else -int(i in adj[j])) for j in J] + [Fraction(w[i])]
        for i in J
    ]
    for i in range(len(J)):
        A[i] = [a / A[i][i] for a in A[i]]
        for j in range(len(J)):
            if i != j:
                A[j] = [x - A[j][i] * y for x, y in zip(A[j], A[i])]
    return tuple(row[-1] for row in A)


@lru_cache(None)
def volume_ratio(w, J):
    if not J:
        return Fraction(1)
    a = root_coeffs(w, J)
    return sum(a[k] * volume_ratio(w, J[:k] + J[k + 1 :]) for k in range(len(J)))


def facets(w):
    return 2 * W * sum(theta[k] * volume_ratio(w, I[:k] + I[k + 1 :]) for k in I)


def chambers():
    # The vector v is twice the simple-root coordinates of w^{-1}rho.
    # Its Dynkin labels h are integral and nonzero throughout.
    v = tuple(int(2 * a) for a in root_coeffs(rho, I))
    h = rho
    assert tuple(2 * v[i] - sum(v[j] for j in adj[i]) for i in I) == (2,) * 7
    L = 1
    for j in range(1, 18):
        L = L * j // gcd(L, j)
    table = {j: L // j for j in range(-17, 18) if j}
    total = [0] * 8
    count = 0
    stack = [(v, h)]
    while stack:
        v, h = stack.pop()
        count += 1
        # Common denominator 2^7*L^7, with source lattice index two.
        numer = 2 * v[0]
        for x in h:
            numer *= table[x]
        for i in I:
            total[i] += numer * v[i] ** 6
        total[7] += numer * sum(v) ** 6
        for i, x in enumerate(h):
            if x < 0:
                continue
            new = list(h)
            new[i] = -x
            for j in adj[i]:
                new[j] += x
            if any(z < 0 for z in new[:i]):
                continue
            vv = list(v)
            vv[i] -= 2 * x
            stack.append((tuple(vv), tuple(new)))
    assert count == W
    print("Weyl chambers", count)
    return [Fraction(x, (2 * L) ** 7) for x in total]


if __name__ == "__main__":
    graph()
    weights = [tuple(int(i == j) for j in I) for i in I] + [rho]
    answer = [facets(w) for w in weights]
    assert all(x.denominator == 1 for x in answer)
    assert answer == chambers()
    caps = [7 * x / 2 for x in answer]
    assert caps == [
        149184,
        1707552,
        9547776,
        108388224,
        31237920,
        3874752,
        64512,
        781348135680,
    ]
    print("mixed volumes", list(map(int, answer)))
    print("bounds per base degree", list(map(int, caps)))
    print("box bound per base degree and D^6", 2 * 7 * factorial(7) * 34**6)
