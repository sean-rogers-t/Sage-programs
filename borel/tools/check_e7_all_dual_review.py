"""Independent E7 dual no-line checks. Run python -B tools/check_e7_all_dual_review.py.

Only SymPy is required. See E7_ALL_DUAL_REVIEW.md. The forest algorithm
uses directed paths in the simple diagram. Labels are symbolic throughout.
"""

from collections import Counter
from itertools import combinations, product

import sympy as sp

I = tuple(range(7))
edges = ((0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6))
C = sp.Matrix(
    7, 7, lambda i, j: 2 * int(i == j) - int((i, j) in edges or (j, i) in edges)
)
G = C.inv()
N = tuple(frozenset(j for j in I if C[i, j] < 0) for i in I)


def code(S):
    return "".join(str(i + 1) for i in sorted(S))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def roots():
    """Close the simple roots under simple reflection."""
    unit = [tuple(int(i == j) for j in I) for i in I]
    todo = unit[:]
    seen = set()
    while todo:
        x = todo.pop()
        if x in seen:
            continue
        seen.add(x)
        for i in I:
            y = sum(x[j] for j in N[i]) - x[i]
            todo.append(x[:i] + (y,) + x[i + 1 :])
    P = sorted(x for x in seen if min(x) >= 0)
    assert len(seen) == 126 and len(P) == 63
    return P


def dual_cone(B, layer):
    """Cost c must satisfy m.c > c_i whenever m_i is nonzero, except basis terms."""
    assert abs(B.det()) == 1
    inv = B.inv()
    for g in layer:
        m = tuple(map(int, inv * sp.Matrix(g)))
        assert sum(m) == 1
        if min(m) < 0:
            yield g, m


def possible_zeros(L):
    # Exact test on the entire positive label cone.
    for k in range(1, 8):
        for Z in combinations(I, k):
            row = tuple(sum(col[i] for i in Z) for col in zip(*L))
            if not any(row) or min(row) < 0 < max(row):
                yield frozenset(Z)


def columns(parent):
    cols = []
    for i in I:
        path = {i}
        while i in parent:
            i = parent[i]
            assert i not in path
            path.add(i)
        cols.append(tuple(int(j in path) for j in I))
    return cols


def search(S, layer):
    rem = sorted(set(I) - set(S))
    for dest in product(*(sorted(N[j]) for j in rem)):
        parent = dict(zip(rem, dest))
        if any(parent.get(j) == i for i, j in parent.items()):
            continue
        cols = columns(parent)
        assert all(g in layer for g in cols)
        B = sp.Matrix(cols).T
        L = (2 * B.inv() * G)[:, list(S)].tolist()
        assert all(x.is_integer for row in L for x in row)
        Z = list(possible_zeros([tuple(map(int, row)) for row in L]))
        if any(len(z) == 1 for z in Z) or any(not x & y for x, y in combinations(Z, 2)):
            continue
        inequalities = [
            tuple(b - int(j == i) for j, b in enumerate(m))
            for g, m in dual_cone(B, layer)
            for i, a in enumerate(m)
            if a
        ]
        for h in (1, 2):
            for costs in product(range(h + 1), repeat=7):
                if min(costs) or costs.count(h) < 2:
                    continue
                if any(costs[i] < costs[j] for i, j in parent.items()):
                    continue
                T = frozenset(i for i in I if costs[i] == h)
                if any(not z & T or not T - z for z in Z):
                    continue
                if all(dot(x, costs) > 0 for x in inequalities):
                    return costs, T, Z
    return None


def mixed(P):
    for k in range(2, 8):
        for S in combinations(I, k):
            layer = [g for g in P if sum(g[i] for i in S) == 1]
            if len(layer) > 7:
                yield S, layer


def exception(P, name, basis, costs, expected):
    cols = [tuple(map(int, row)) for row in basis.split()]
    B = sp.Matrix(cols).T
    S = [int(k) - 1 for k in name]
    layer = [g for g in P if sum(g[i] for i in S) == 1]
    assert all(g in layer for g in cols)
    assert (B.inv() * G)[:, S] == sp.Matrix(expected)
    top = {}
    for g, m in dual_cone(B, layer):
        order = dot(m, costs)
        assert all(order >= costs[i] for i in I if m[i])
        tied = tuple(i for i in I if m[i] and costs[i] == order)
        if tied:
            top[m] = tied
    print(name, "extra terms", len(top))
    return top


def support16(P):
    top = exception(
        P,
        "16",
        "0000010 0000011 0000110 0001110 0101110 0011110 1000000",
        (0, 0, 2, 3, 4, 4, 4),
        [(-2, -3), (1, 2), (-1, -1), (-1, -1), (2, 3), (3, 4), (2, 2)],
    )
    assert top == {
        tuple(-int(i == 0) + int(i == 1) + int(i == j) for i in I): (j,)
        for j in range(2, 6)
    }
    # k(theta) has degree two on the full label cone.
    a, b, h = sp.symbols("a b h")
    rho, D, B = -a / 2, a / 2 + b, b / 2
    f = B + (B - D) * h
    g = h * (rho - B + (rho - B + D) * h)
    assert sp.expand(g).coeff(h, 2) == b / 2
    assert sp.simplify(sp.resultant(f, g, h) - B * rho * D) == 0


def support13(P):
    top = exception(
        P,
        "13",
        "0010000 0011000 0111000 0011100 0011110 0011111 1000000",
        (0, 1, 1, 1, 2, 2, 2),
        [(-1, -2), (-1, -2), (2, 4), (1, 2), (1, 2), (1, 2), (2, 3)],
    )
    assert top == {
        tuple(-int(i == 1) + int(i == 2) + int(i == j) for i in I): (
            (1, 2, 3) if j == 3 else (j,)
        )
        for j in (3, 4, 5)
    }
    r, A, B, D = sp.symbols("r A B D")
    p = (A + r * D) * (B + r * D)
    F = sp.expand(sp.diff(p, r) * r * (1 - r) - 2 * (1 - 2 * r) * p)
    assert F == sp.expand(
        2 * D**2 * r**3
        + 3 * D * (A + B) * r**2
        + (4 * A * B - D * (A + B)) * r
        - 2 * A * B
    )
    # Distinct absolute values of the stationary values, over Q.
    f = F.subs({A: 1, B: 2, D: 1})
    assert f == 2 * r**3 + 9 * r**2 + 5 * r - 4
    intervals = []
    for i in (-3671, -1262, 431):
        x, y = sp.Rational(i, 1000), sp.Rational(i + 1, 1000)
        assert f.subs(r, x) * f.subs(r, y) < 0

        def bounds(t):
            a, b = t.subs(r, x), t.subs(r, y)
            assert a * b > 0
            return sorted([abs(a), abs(b)])

        a, b = bounds(1 + r)
        c, d = bounds(2 + r)
        e, g = bounds(r)
        h, j = bounds(1 - r)
        intervals.append((a * c / (g * j) ** 2, b * d / (e * h) ** 2))
    assert 0 < intervals[0][0] and all(
        u[1] < v[0] for u, v in zip(intervals, intervals[1:])
    )
    print("13 bounds for absolute stationary values", intervals)


def main():
    P = roots()
    costs = Counter()
    ties = Counter()
    rem = []
    for S, layer in mixed(P):
        result = search(S, layer)
        if result is None:
            rem.append(code(S))
        else:
            d, T, Z = result
            costs[max(d)] += 1
            ties[len(T)] += 1
    assert rem == ["13", "16"]
    assert costs == {1: 69, 2: 32}
    assert ties == {2: 25, 3: 34, 4: 24, 5: 13, 6: 5}
    print("101 mixed supports, maximum costs", costs, "tied sizes", ties)
    support16(P)
    support13(P)


if __name__ == "__main__":
    main()
