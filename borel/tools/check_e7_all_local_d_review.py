"""Independent E7 D-face exclusions. Run with python -B tools/check_e7_all_local_d_review.py."""
from itertools import combinations, product
from fractions import Fraction as F
from functools import lru_cache
from math import prod
import sympy as sp

I = frozenset(range(7))
edges = ((0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6))
N = tuple(frozenset(j for j in I if (i, j) in edges or (j, i) in edges) for i in I)
G = sp.Matrix(7, 7, lambda i, j: 2 * int(i == j) - int(j in N[i])).inv() * 2
A = tuple(tuple(int(G[i, j]) for j in I) for i in I)


def sets(S, l=1):
    for k in range(l, len(S) + 1):
        for X in combinations(sorted(S), k):
            yield frozenset(X)


def digits(S):
    return "".join(str(i + 1) for i in sorted(S))


def comps(S):
    S = set(S)
    while S:
        T = {S.pop()}
        while T2 := S.intersection(set.union(set(), *(set(N[i]) for i in T))):
            T |= T2
            S -= T2
        yield T


def mixed(S):
    L = set()
    for T in comps(I - S):
        pairs = [(j, k) for j in T for k in N[j] & S]
        if len(pairs) != 1:
            return True
        i, j = pairs[0]
        if j in L or len(N[i] & T) > 1 or any(len(N[k] & T) > 2 for k in T):
            return True
        L.add(j)
    return False


@lru_cache(None)
def vertices(R, excluded):
    G = sorted(R)
    m = len(G)
    M = sp.Matrix(
        [[int(i in K) for i in G] for K in excluded]
        + [[-int(j == k) for k in G] for j in G]
    )
    b = sp.Matrix([2] * len(excluded) + [0] * m)
    P = set()
    for rows in combinations(range(M.rows), m):
        A = M[list(rows), :]
        if not A.det():
            continue
        x = A.inv() * b[list(rows), :]
        if min(b - M * x) >= 0:
            assert all(z.is_Integer for z in x)
            P.add(tuple(map(int, x)))
    return P


def budget(S, C):
    R = I - C
    choices = []
    for i in sorted(R):
        stack = [(i,)]
        paths = set()
        while stack:
            path = stack.pop()
            j = path[-1]
            if j in S:
                if i == j or j in C or N[j] & C:
                    paths.add(R & frozenset(path))
            else:
                stack.extend(path + (t,) for t in N[j] - set(path))
        choices.append(paths)
    for choice in product(*choices):
        P = vertices(R, frozenset(choice))
        U = [
            [
                sum(A[i][j] * s for i, s in zip(sorted(R), v))
                - 2 * sum(A[i][j] for i in S)
                for j in S
            ]
            for v in P
        ]
        if any(max(row) > 0 for row in U) or any(not any(row) for row in U):
            return True
    return False


def cases():
    for C in sets(I, 4):
        if C == I:
            continue
        for S in sets(I, 2):
            if not mixed(S):
                continue
            active = [T for T in comps(C) if T & S]
            if not any(any(len(N[j] & T) == 3 for j in T) for T in active):
                continue
            if any(len(T) <= 2 for T in active):
                continue
            if budget(S, C):
                yield digits(S), digits(C)


def dominant(S, C):
    stack = [tuple(tuple(int(i == j) for j in S) for i in I)]
    while stack:
        M = stack.pop()
        rows = [sum(a) for a in M]
        if all(rows[i] >= 0 for i in C):
            yield M
        for i in I:
            if rows[i] <= 0:
                continue
            if any(rows[j] + int(j in N[i]) * rows[i] < 0 for j in range(i)):
                continue
            P = list(M)
            for j in N[i]:
                P[j] = tuple(a + b for a, b in zip(M[i], M[j]))
            P[i] = tuple(-x for x in M[i])
            stack.append(tuple(P))


def projected(ss, cc):
    S = tuple(int(i) - 1 for i in ss)
    C = tuple(int(i) - 1 for i in cc)
    R = sorted(I - set(C))
    E = G.extract(R, S)
    div = abs(
        next(
            b
            for h in combinations(range(len(R)), len(S))
            if (b := int(E[list(h), :].det()))
        )
    )
    rows = []
    count = 0
    for M in dominant(S, C):
        count += 1
        B = [[sum(A[i][k] * M[k][j] for k in I) for j in range(len(S))] for i in R]
        for t in range(1, div):
            N = [
                [div * w - t * int(E[i, j]) for j, w in enumerate(row)]
                for i, row in enumerate(B)
            ]
            if any((min(row) >= 0 or max(row) <= 0) and any(row) for row in N):
                continue
            if len(S) == 2:
                u = next(((-y, x) for x, y in N if x or y), None)
                assert u
            else:
                u = None
                for (a, b, c), (d, e, f) in combinations(N, 2):
                    u = (b * f - c * e, c * d - a * f, a * e - b * d)
                    if any(u):
                        break
                if not any(u):
                    print("rank low", ss, cc, t, div, N)
                    assert False
            if min(u) <= 0 <= max(u):
                continue
            if any(sum(a * b for a, b in zip(row, u)) for row in N):
                continue
            l = tuple(F(i, u[0]) for i in u)
            c = F(t, div)
            tau = tuple(sum(a * b for a, b in zip(M[j], l)) / c for j in C)
            rows.append((l, c, tau))
    print(ss, cc, count, div, rows)
    return rows


def binomial(n, j):
    t = 1
    for i in range(1, j + 1):
        t = t * (n - i + 1) // i
    return t


def terms(u=(1, 2, 3, 4, 5)):
    I = range(5)
    b = [F(1)] * 3 + [F(-2, 3)] * 2
    P = {}
    for n in (0, 2, 4):
        for S in combinations(I, n):
            z = 1 / (F(6) ** (n // 2) * prod(b[i] for i in S))
            d = -sum(u[i] for i in S)
            sig = [1 if i in S else -1 for i in I]
            q = 0
            den = [F(1)] + [F(0)] * 5
            for i, j in combinations(I, 2):
                a = sig[i]
                c = sig[j]
                base = F(6) ** ((a + c) // 2) * b[i] ** a * b[j] ** c
                e = a * u[i] + c * u[j]
                h = int(base == 1)
                fr = [F(int(k + h == 0)) - base * binomial(e, k + h) for k in range(6)]
                assert fr[0]
                den = [sum(den[l] * fr[k - l] for l in range(k + 1)) for k in range(6)]
                q += h
            assert q <= 3
            inv = []
            for k in range(6):
                inv.append(
                    (int(k == 0) - sum(den[l] * inv[k - l] for l in range(1, k + 1)))
                    / den[0]
                )
            P[S] = (z, d, q, inv)
    return P


def jet(P, n, k):
    return sum(
        z**n * sum(binomial(n * d, j) * inv[k + q - j] for j in range(k + q + 1))
        for z, d, q, inv in P.values()
    )


def spin():
    x, a, b = sp.symbols("x a b")
    # A repeated coordinate a and three other distinct letters.
    Q = x**3 + b * x**2 + 8 / a**2 * x + 4 / a
    P = (x - a) * Q
    R = (x * x - 1) * (sp.diff(P, x) + Q) - x * P + x**5 * P.subs(x, 1 / x)
    coef = [sp.factor(sp.expand(R).coeff(x, i)) for i in range(6)]
    assert coef[0] == coef[5] == 0 and coef[1] == -coef[3] and coef[2] == -coef[4]
    bs = (2 * a * a + 4) / (3 * a)
    assert sp.factor(coef[2].subs(b, bs)) == 0
    assert (
        sp.simplify(3 * a * a * coef[1].subs(b, bs) - (4 * a * a - 9) * (a * a + 8))
        == 0
    )
    for v in (sp.Rational(3, 2), sp.sqrt(-8)):
        U = sp.expand((x - a) * P.subs(b, bs)).subs(a, v)
        assert not sp.simplify(U.subs(x, -1))
        assert sp.simplify(sp.diff(U, x, 2).subs(x, -1)) != 0
    data = terms()
    lead = data[()][3][2]
    assert lead == F(4275044352, 244140625)
    assert all(abs(z) <= F(3, 8) for S, (z, d, q, inv) in data.items() if S)
    M = sum(
        6 * max(abs(a) for a in inv) * (abs(d) + 5) ** 5
        for S, (z, d, q, inv) in data.items()
        if S
    )
    assert M * 42**5 * F(3, 8) ** 42 < lead and 3 * 43**5 < 8 * 42**5
    for d in range(1, 42):
        assert all(jet(data, d, k) == 0 for k in (-3, -2, -1))
        assert jet(data, d, 2) != 0
    # Extra low-label check using the minuscule character itself.
    for j in range(3):
        assert jet(data, 1, j) == sum(
            z * binomial(d, j) for z, d, q, inv in data.values()
        )
    print("spin Weyl jet", lead, "tail bound", M)


if __name__ == "__main__":
    cand = list(cases())
    assert set(cand) == {
        ("27", "2345"),
        ("37", "2345"),
        ("57", "2345"),
        ("127", "2345"),
        ("17", "12345"),
        ("27", "12345"),
    }
    for S, C in cand + [("26", "2345")]:
        assert projected(S, C) == {
            ("17", "12345"): [((1, 2), F(1, 2), (0, 2, 0, 0, 4))],
            ("27", "12345"): [((1, 3), F(1, 3), (0, 0, 0, 3, 9))],
        }.get((S, C), [])
    spin()
