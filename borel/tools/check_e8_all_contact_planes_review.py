"""Direct sparse inverse-series tests for E8_ALL_CONTACT_GAP.md, in characteristic zero.
Imports only integer witness strings. Rebuilds the root configuration in Euclidean coordinates.
"""
from collections import defaultdict, Counter
from itertools import combinations, product
import sympy as sp
from check_e8_all_contact_planes import TABLE


def ei(i):
    return sp.eye(8).row(i)


I = range(8)
B = sp.Matrix.vstack(
    (ei(0) + ei(7) - sum((ei(i) for i in range(1, 7)), sp.zeros(1, 8))) / 2,
    ei(0) + ei(1),
    *(ei(i) - ei(i - 1) for i in range(1, 7)),
)
G = B.T.inv() * B.inv()
assert G == G.T and G == (B * B.T).inv()
roots = [
    a * ei(i) + b * ei(j)
    for i, j in combinations(I, 2)
    for a, b in product((-1, 1), repeat=2)
]
roots += [sp.Matrix([s]) / 2 for s in product((-1, 1), repeat=8) if sum(s) % 4 == 0]
R = sp.Matrix.vstack(*roots) * B.inv()
positive = [tuple(map(int, r)) for r in R.tolist() if min(r) >= 0]
assert len(positive) == 120


def flags():
    for line in TABLE.splitlines():
        S, s = line.split()
        J = tuple(int(i) - 1 for i in S)
        cost = [ord(a) - ord("I") if a.isalpha() else int(a) for a in s]

        def val(v):
            return sum(a * b for a, b in zip(cost, v))

        layer = sorted(
            (v for v in positive if sum(v[j] for j in J) == 1),
            key=lambda v: (val(v), tuple(reversed(v))),
        )
        X = sp.Matrix(layer)
        basis = list(X.T.rref()[1])
        V = X[basis, :]
        assert abs(V.det()) == 1
        U = X * V.inv()
        A = (G[list(J), :] * V.inv()).T
        r = tuple(-val(layer[i]) for i in basis)
        rows = [tuple(map(int, v)) for v in U.tolist()]
        yield S, J, rows, r, A


def sign(M):
    return (min(M) >= 0 and max(M) > 0) or (max(M) <= 0 and min(M) < 0)


def walkcheck(rows, r, A):
    # Compute the first potentially visible terms via paths of the exact inverse matrix.
    # Each weighted off-diagonal matrix term is retained separately.
    assert min(r) == 0 and r.count(0) >= 2
    assert all(sign(A.row(i)) for i in I)
    if r.count(0) == 2:
        assert sign(A.row(0) + A.row(1))
    extras = [m for m in rows if sum(map(abs, m)) > 1]

    def height(m):
        return -sum(a * b for a, b in zip(m, r))

    routes = defaultdict(set)
    for m in extras:
        for i in I:
            if m[i]:
                assert height(m) + r[i] > 0
                for j in I:
                    if m[i] * (m[j] - int(i == j)):
                        routes[i].add((j, height(m) + r[i]))
    # Explicitly enumerate all off-diagonal chains to the largest relevant order.
    for k in I:
        c = A.row(k).T * A.row(k)
        for m in extras:
            initial = height(m)
            for i, j in product(I, repeat=2):
                if not m[i] * (m[j] - int(i == j)):
                    continue
                total = initial + r[i] + r[j]
                assert total >= 1
                # For every coordinate of this source vector, the direct diagonal
                # path and all later paths through the Neumann series are bounded.
                for a in I:
                    if not m[a]:
                        continue
                    if a == k:
                        assert total >= r[k]
                        if total == r[k]:
                            assert all(
                                m[q] == (q == i) + (q == j) - (q == k) for q in I
                            )
                            c += (
                                m[k]
                                * m[i]
                                * (m[j] - int(i == j))
                                * A.row(i).T
                                * A.row(j)
                            )
                    if total >= r[k]:
                        continue
                    stack = {(a, total)}
                    while stack:
                        b, s = stack.pop()
                        for dest, d in routes[b]:
                            if s + d > r[k]:
                                continue
                            assert dest != k
                            stack.add((dest, s + d))
        assert sign(c)
    return len(extras)


def defining(J):
    outside = set(I) - set(J)
    while outside:
        i = min(outside)
        D = set()
        for r in positive:
            T = {j for j in I if r[j]}
            if i in T and T <= outside:
                D.update(T)
        outside -= D
        retained = [
            r for r in positive if all(v == 0 or j in D for j, v in enumerate(r))
        ]
        if 2 * len(retained) != len(D) * (len(D) + 1):
            return False
        join = {j for j in D for k in J if B.row(j).dot(B.row(k)) < 0}
        if len(join) != 1:
            return False
        j = next(iter(join))
        if sum(1 for k in D if B.row(j).dot(B.row(k)) < 0) > 1:
            return False
    return True


def elementary():
    H, d, b, q = sp.symbols("H d b q")
    A = (H + d) / (1 + d)
    assert sp.simplify((H - 1) * A - (H + d) * (H - A) / d) == 0
    assert sp.simplify(H * (H - 1) / (H - 1 + (H + d) / d) - (H - A)) == 0
    assert sp.simplify((H + d) * (H - A) - d * (H - 1) * A) == 0
    # The component of an earlier displacement surviving at order 1 is
    # fixed by the radial derivative.
    assert sp.simplify((1 + d) / (H + d) - 1 / A) == 0
    # Last-arrival identity on the moving normal, and exponent difference.
    assert sp.simplify(b / H * (-H) + b) == 0
    assert sp.simplify(b - 1 - b * (H - 1) / H - (b / H - 1)) == 0


if __name__ == "__main__":
    summary = Counter()
    totals = 0
    for S, J, rows, r, A in flags():
        n = walkcheck(rows, r, A)
        totals += n
        if n:
            summary[defining(J)] += 1
        for i in I:
            assert sign(
                2 * sum((G[j, list(J)] for j in J), sp.zeros(1, len(J))) - G[i, list(J)]
            )
            assert (
                min(
                    2 * sum((G[j, list(J)] for j in J), sp.zeros(1, len(J)))
                    - G[i, list(J)]
                )
                >= 0
            )
    elementary()
    print(
        "Direct walk test",
        totals,
        "extra roots. Mixed supports by defining character",
        dict(summary),
    )
    assert summary == {False: 115, True: 110}
