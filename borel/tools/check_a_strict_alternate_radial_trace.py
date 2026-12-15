"""Finite arithmetic controls for A_STRICT_ALTERNATE_RADIAL_TRACE.md.

Run with Python 3 and SymPy. The exponent enumeration tests a finite
matrix lemma in the genus-one part of the proof.
"""

from collections import Counter
from itertools import combinations, permutations, product

import sympy as sp


def check_traces():
    # On a cubic fiber, annihilate 1 and s with a weighted trace.
    s = sp.symbols("s0:3")
    w = [s[1] - s[2], s[2] - s[0], s[0] - s[1]]
    p = sp.Symbol("p")
    z = [p + u for u in s]
    assert sum(w) == 0
    assert sum(a * x for a, x in zip(w, s)).expand() == 0
    residual = sum(a * x**2 for a, x in zip(w, s))
    assert residual.expand() != 0
    assert sp.cancel(sp.prod(z) * sum(a / x for a, x in zip(w, z)) - residual) == 0

    # Difference formulas (7) and (10) for three arbitrary points.
    u = sp.symbols("u0:3")
    h = sp.symbols("h0:3")
    a, b, c, t = sp.symbols("a b c t")
    z = [p + ui + b * hi for ui, hi in zip(u, h)]
    norm = sp.prod(z)
    x = -(u[0] - u[1]) / (h[0] - h[1])
    ratio = (t**2 / z[0] - t**2 / z[1]) / (z[0] - z[1])
    assert sp.cancel(ratio + t**2 * z[2] / norm) == 0
    G = [a * ui + c * hi for ui, hi in zip(u, h)]
    assert sp.cancel((G[0] - G[1]) / (z[0] - z[1]) + (c - a * x) / (x - b)) == 0
    G = [p + a * si + b * t * si + c * si**2 for si in s]
    for i, j, k in permutations(range(3)):
        line = a + b * t + c * (sum(s) - s[k])
        assert sp.expand(G[i] - G[j] - (s[i] - s[j]) * line) == 0
    print("Cubic trace and two-sheet difference identities verified")


def check_kernel():
    # Exact substitution after cancellation for both letter types.
    X, Y = sp.symbols("X Y")
    p = tuple(map(sp.Integer, [-5, -2, 3]))
    q = tuple(map(sp.Integer, [-4, 1, 7]))

    def P(x):
        return sp.prod(x - t for t in p)

    def Q(x):
        return sp.prod(x - t for t in q)

    def R(x):
        return Q(x) / P(x)

    count = Counter()
    for j, k in product(range(3), repeat=2):
        f = (X - q[k]) / (X - p[j])
        for kind, F in enumerate([f, R(X) / f]):
            ratio = sp.cancel(F / F.subs(X, Y) * R(Y) / R(X))
            for l, m in product(range(3), repeat=2):
                u, v = p[l], q[m]
                expected = 0
                if kind == 0 and (j, k) == (l, m):
                    expected = -(u - v) ** 2
                    expected *= P(X).diff(X).subs(X, u) * Q(Y).diff(Y).subs(Y, v)
                    expected /= Q(u) * P(v)
                elif kind == 1 and j != l and k != m:
                    expected = (u - p[j]) * (v - q[k]) / ((u - q[k]) * (v - p[j]))
                assert ratio.subs({X: u, Y: v}) == expected
                count[kind, bool(expected)] += 1
    print("Endpoint ratio entries by type and nonvanishing:", dict(count))

    cases = 0
    for sigma, tau in product(permutations(range(3)), repeat=2):
        for row in range(3):
            for col in set(range(3)) - {sigma[row], tau[row]}:
                survivors = [(j, k) for j, k in enumerate(tau) if j != row and k != col]
                assert len(survivors) == 1
                j, k = survivors[0]
                assert {col, k} == set(range(3)) - {tau[row]}
                cases += 1
    print("Six-slot singleton cross-ratio witnesses:", cases)


def check_exponent_matrices():
    allowed = {
        2: set(permutations((2, 0, 0))) | set(permutations((1, 1, 0))),
        3: set(permutations((2, 1, 0))),
        4: set(permutations((2, 1, 1))) | set(permutations((2, 2, 0))),
    }
    domain = (allowed[2] | allowed[3] | allowed[4]) - set(permutations((1, 1, 0)))
    corners = set(permutations((2, 2, 0)))
    side_conflicts = [
        {row for row in domain if row[i] == 2 and len(set(row)) == 2 and row not in corners}
        for i in range(3)
    ]
    assert all(len(conflict) == 2 for conflict in side_conflicts)
    candidates = set()
    for u, v in combinations(sorted(corners), 2):
        inverse = sp.Matrix([u, v, (1, 1, 1)]).inv()
        for U, V in product(sorted(allowed[4]), repeat=2):
            M = inverse * sp.Matrix([U, V, (1, 1, 1)])
            assert M * sp.ones(3, 1) == sp.ones(3, 1)
            candidates.add(sp.ImmutableMatrix(M))
    survivors = []
    row_sets = 0
    for M in candidates:
        legal = [
            row
            for row in sorted(domain)
            if tuple(sp.Matrix([row]) * M) in allowed[sum(row)]
        ]
        survived = False
        for rows in combinations(legal, 7):
            selected = set(rows)
            if len(selected & corners) < 2 or not (selected & allowed[3]):
                continue
            if any(bad <= selected for bad in side_conflicts):
                continue
            survived = True
            row_sets += 1
        if survived:
            survivors.append(M)
            assert M.T * M == sp.eye(3) and set(M) == {0, 1}
    assert len(survivors) == 6
    print("Candidate matrices, surviving permutations, row choices:", len(candidates),
          len(survivors), row_sets)


if __name__ == "__main__":
    check_traces()
    check_kernel()
    check_exponent_matrices()
