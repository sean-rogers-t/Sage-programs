"""E7 interior attachment and large-support controls. Run from borel with Python 3."""

from check_e7_all_local_d_review import (
    G,
    I,
    N,
    sets,
    digits,
    mixed,
    comps,
    budget,
    dominant,
    A,
)
from itertools import combinations
import sympy as sp


def many():
    totals = {}
    for C in sets(I, 3):
        if C == I:
            continue
        for S in sets(I, 2):
            if not mixed(S):
                continue
            active = [T for T in comps(C) if T & S]
            if any(len(T) <= 2 for T in active):
                continue
            if any(any(len(N[j] & T) == 3 for j in T) for T in active):
                continue
            if not any(len(T & S) >= 2 for T in active):
                continue
            if budget(S, C):
                key = max(len(T & S) for T in active)
                totals.setdefault(key, []).append(digits(S) + "@" + digits(C))

    assert set(totals) == {2}
    assert len(totals[2]) == 39
    print("A-chain rows at two labels", len(totals[2]), "and none above")
    print(
        [
            w
            for w in totals[2]
            if any(
                len(T) == 4 and len(T & {int(j) - 1 for j in w.split("@")[0]}) == 2
                for T in comps({int(i) - 1 for i in w.split("@")[1]})
            )
        ]
    )


def projection():
    S = (0, 2, 6)
    C = (0, 2, 3, 4)
    R = (1, 5, 6)
    E = G.extract(R, S)
    x = sp.Symbol("x")
    count = 0
    answers = set()
    for M in dominant(S, C):
        B = sp.Matrix(
            [[sum(A[i][k] * M[k][j] for k in range(7)) for j in range(3)] for i in R]
        )
        if min(max(row) for row in B.tolist() + (E - B).tolist()) <= 0:
            continue
        fail = False
        for i, j in combinations(range(3), 2):
            Z = B[i, :].T * E[j, :] - B[j, :].T * E[i, :]
            Z = Z + Z.T
            if (min(Z) >= 0 and max(Z) > 0) or (max(Z) <= 0 and min(Z) < 0):
                fail = True
                break
        if fail:
            continue
        count += 1
        L = B - x * E
        assert sp.expand(L.det()) != 0
        for c in sp.polys.polytools.ground_roots(sp.Poly(L.det(), x)):
            if not 0 < c < 1:
                continue
            K = L.subs(x, c).nullspace()
            assert len(K) == 1
            if min(K[0]) <= 0:
                continue
            D = K[0] / K[0][0]
            l = G[:, list(S)] * D / 2
            assert (sum(l[i] for i in S), sum(l[i] for i in R)) == (77, 75)
            answers.add((c, tuple(D)))
    assert count == 4
    assert answers == {(sp.Rational(2, 3), (1, 4, 6))}
    print("projection survivors", count, answers)


def identity():
    x, y, u, v, b, c = sp.symbols("x y u v b c")
    L = lambda x, u, b: sp.Matrix([[u - x * b, 1 + x * (u - x * b)], [b, x * b]])
    t = x - y
    assert (
        sp.expand(
            (1 + t * u - t * t * b) * (1 - t * v - t * t * c)
            - 1
            - t * (u - v)
            + t * t * (L(x, u, b) * L(y, v, c)).trace()
        )
        == 0
    )
    # One independent test of the generating-series continuation at a double letter.
    z = sp.Symbol("z")
    P = 1 / ((1 - z * x) * (1 - z * y))
    assert sp.cancel(t * P.diff(x, y) - P.diff(x) + P.diff(y)) == 0
    assert sp.cancel((P.diff(x, x) - 2 * P.diff(x, y)).subs(y, x)) == 0


if __name__ == "__main__":
    identity()
    many()
    projection()
