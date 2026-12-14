"""Independent E7 rectangle projection check by descending in simple-root coordinates."""
from itertools import combinations
from functools import reduce
import sympy as sp
from check_e7_all_local_d_review import A, N, I, sets, mixed, budget, digits, comps


def orbit(S, J):
    S, J = [tuple(sorted(int(j) - 1 for j in v)) for v in (S, J)]
    R = sorted(I - set(J))
    E = tuple(tuple(A[i][j] for j in S) for i in range(7))
    seen = set()
    q = [E]

    while q:
        B = q.pop()
        if any(max(B[i]) <= 0 for i in R):
            continue
        s = tuple(map(sum, B))
        if s in seen:
            continue
        seen.add(s)
        w = tuple(2 * s[i] - sum(s[k] for k in N[i]) for i in range(7))
        for i in I:
            if w[i] > 0:
                row = tuple(sum(B[k][j] for k in N[i]) - B[i][j] for j in range(len(S)))
                q.append(B[:i] + (row,) + B[i + 1 :])
        if min(w[j] for j in J) < 0:
            continue
        if any(B[i] == E[i] for i in R):
            continue

        ok = True
        for i, j in combinations(R, 2):
            a = [
                B[i][k] * E[j][l]
                - B[j][k] * E[i][l]
                + B[i][l] * E[j][k]
                - B[j][l] * E[i][k]
                for k in range(len(S))
                for l in range(k + 1)
            ]
            if any(a) and (min(a) >= 0 or max(a) <= 0):
                ok = False
                break
        if ok:
            H = [
                [2 * B[i][k] - sum(B[j][k] for j in N[i]) for k in range(len(S))]
                for i in J
            ]
            yield sp.Matrix([B[i] for i in R]), sp.Matrix([E[i] for i in R]), sp.Matrix(
                H
            )


def test(ss, jj):
    ans = []

    t = sp.Symbol("t")
    for B, E, H in orbit(ss, jj):
        if (
            jj == "4567"
            and ss in ("57", "157")
            and sum(int(max(row)) > 0 for row in H.tolist()) > 2
        ):
            continue
        P = B - t * E
        d = len(ss)
        polys = [
            sp.Poly(P[list(K), :].det(), t) for K in combinations(range(B.rows), d)
        ]
        f = reduce(sp.gcd, polys)
        assert not f.is_zero
        for c in sp.polys.polytools.ground_roots(f):
            if not 0 < c < 1:
                continue
            M = P.subs(t, c)
            if any(any(a) and (min(a) >= 0 or max(a) <= 0) for a in M.tolist()):
                continue
            Z = M.nullspace()
            assert len(Z) == 1
            z = Z[0]
            if min(z) > 0:
                ans.append((tuple(z / z[0]), c, tuple(H * z / z[0] / (2 * c))))
    return ans


def review():
    # Reuse the exact budget test, but reconstruct all attachments.
    groups = {}
    count = 0
    for S in sets(I, 2):
        if not mixed(S):
            continue
        for C in sets(I, 3):
            if C == I:
                continue
            active = [T for T in comps(C) if T & S]
            if not active:
                continue
            if any(
                len(T & S) != 1
                or any(len(N[i] & T) > 2 for i in T)
                or len(N[next(iter(T & S))] & T) != 2
                for T in active
            ):
                continue
            if not budget(S, C):
                continue
            assert len(active) == 1 and len(I - C) >= 2
            count += 1
            J = active[0]
            special = []
            for i in I - C:
                if i not in S and N[i].isdisjoint(J):
                    continue
                nbr = N[i] & C
                inner = [j for j in nbr if len(N[j] & C) > 1]
                assert all(j in J for j in inner)
                if len(nbr) > 2:
                    assert (digits(S), digits(C), i + 1) == ("16", "23567", 4)
                if inner or len(nbr) > 1:
                    special.append((i, bool(inner), len(nbr)))
            if special:
                groups.setdefault((digits(S), digits(J)), []).append((S, C, special))
    assert (count, sum(map(len, groups.values())), len(groups)) == (62, 37, 28)
    rows = 0
    result = []
    for (ss, jj), g in groups.items():
        vals = test(ss, jj)
        if not vals:
            continue
        rows += len(g)
        for S, C, special in g:
            ((i, inner, deg),) = special
            assert i not in S and deg <= 2
            if not inner:
                continue
            for l, c, m in vals:
                h = [sum(A[t][j] * a for j, a in zip(sorted(S), l)) for t in I]
                extra = sum(h[t] for t in I - C) - sum(h[t] for t in S)
                if extra <= 0:
                    assert (
                        extra == 0
                        and ss == "57"
                        and digits(C) == "3456"
                        and l == (1, 1)
                    )
                    continue
                scale = l[sorted(S).index(next(iter(S & C)))]
                if ss == "16":
                    assert c == sp.Rational(1, 2) and l == (1, sp.Rational(1, 2))
                result.append(
                    (ss + "@" + digits(C), i + 1, tuple(z / scale for z in m))
                )
    assert rows == 15
    expected = [
        ("47@234", 5, (2, 4, 6)),
        ("47@2346", 5, (2, 4, 6)),
        ("467@234", 5, (8, 2, 10)),
        ("47@1345", 2, (3, 12, 3, 3)),
        ("36@12347", 5, (2, 8, 4, 0)),
        ("36@12347", 5, (0, 4, 8, 0)),
        ("16@24567", 3, (2, 4, 2, 0, 0)),
    ]
    expected.extend(
        (s, 5, m)
        for s in ("37@1234", "37@12346")
        for m in ((2, 0, 0, 10), (0, 0, 0, 24))
    )
    assert sorted(result) == sorted(expected)
    for ss in ("57", "157"):
        assert not test(ss, "4567")
    print(
        "Independent rectangle projection 62,37,28,15,11. Two-label projection excludes nonvertex moments."
    )


def fold():
    # Transport in simple-root coordinates, taking the last negative label.
    C = 2 * sp.Matrix(A).inv()
    E = sp.eye(7)
    l = sp.Matrix([6, 7, 10, 14, 11, 8, 4])
    y = sp.Matrix(A) * sp.Matrix([1, 1, -4, 2, 1, 0, 0]) / 2
    assert C * l == 2 * E[:, 0] + E[:, 5]
    assert (2 * y - l)[0] == (2 * y - l)[2] == 0
    W = E
    while min(C * y) < 0:
        i = max(j for j, t in enumerate(C * y) if t < 0)
        R = E - E[:, i] * C[i, :]
        W = R * W
        y = R * y
    assert y == l
    a = W[:, 0]
    b = W.inv().T * (10 * E[:, 0] - 6 * E[:, 2])
    roots = {tuple(E[:, i]) for i in I}
    todo = list(roots)
    while todo:
        r = todo.pop()
        for i in I:
            if 2 * r[i] - sum(r[j] for j in N[i]) != -1:
                continue
            v = tuple(r[j] + int(i == j) for j in I)
            if v not in roots:
                roots.add(v)
                todo.append(v)
    assert len(roots) == 63
    L = sp.Matrix([r for r in roots if r[0] + r[5] == 1])
    assert L.rows == 24
    t = sp.diag(
        *[
            sp.Rational(36, L[:, 0].dot(L[:, 0]))
            if L[i, 0]
            else -sp.Rational(64, L[:, 5].dot(L[:, 5]))
            for i in range(L.rows)
        ]
    )
    J = L.T * t * L
    Z = J.inv() * l
    assert l.dot(Z) == 0 and a.dot(Z) != 0
    # Multiply the four tested row vectors on the right by J^{-1}.
    Q = J.inv() * (L.T * t * sp.diag(*list(L * Z)) * L) * J.inv()
    R = sp.Matrix.vstack(Z.T, l.T * Q, a.T * Q, b.T)
    assert R.rank() == 4
    print("Independent isolated A5 test rank four", list(a), list(b))


if __name__ == "__main__":
    fold()
    review()
