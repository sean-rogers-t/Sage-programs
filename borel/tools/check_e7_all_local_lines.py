"""Finite checks for the no-line argument on the leading E7 branch.

No imports from the other E7 checkers. Uses exact arithmetic over Q.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
import sympy as sp


I = set(range(1, 8))
edges = [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7)]
adj = {j: {k for k in I if (j, k) in edges or (k, j) in edges} for j in I}
C = sp.Matrix([[2 * int(i == j) - int(j in adj[i]) for j in sorted(I)] for i in sorted(I)])
A = C.inv()


def components(V):
    V = set(V)
    while V:
        L = [min(V)]
        for v in L:
            L.extend((V & adj[v]) - set(L))
        V -= set(L)
        yield set(L)


def word(K):
    return "".join(map(str, sorted(K)))


def parents(S, K):
    return sorted(v for v in S if K & adj[v])


def angular(K, S):
    """Classify nondefining components and orient the chain alphabets."""
    b = [j for j in K if len(K & adj[j]) == 3]
    links = parents(S, K)
    if b:
        assert b == [4] and len(K) in (4, 5)
        if len(K) == 4:
            assert links == [1, 6]
            return "d4"
        assert links in ([1, 7], [6])
        return "d5"
    ends = [j for j in K if len(K & adj[j]) <= 1]
    p = [min(ends)]
    while len(p) < len(K):
        (v,) = (K & adj[p[-1]]) - set(p)
        p.append(v)
    d = len(p) + 1
    attach = [p.index(next(iter(adj[j] & K))) + 1 for j in links]
    configs = (attach, [d - a for a in attach])
    if any(set(q) == {1} for q in configs):
        return None
    if d == 5 and len(links) == 3:
        deg = next(q for q in configs if sorted(q) == [1, 3, 4])
    else:
        deg = min(configs, key=sorted)
    return d, dict(zip(links, deg))


def diagrams():
    # Root height criterion for the mixed supports.
    roots = [tuple(int(i == j) for i in sorted(I)) for j in sorted(I)]
    for a in roots:
        coroot = C * sp.Matrix(a)
        for j, v in enumerate(coroot):
            if v == -1:
                z = tuple(k + int(i == j) for i, k in enumerate(a))
                if z not in roots:
                    roots.append(z)
    assert len(roots) == 63
    ordinary = Counter()
    total = Counter()
    shared = {}
    for r in range(2, 8):
        for V in combinations(sorted(I), r):
            S = set(V)
            s = word(S)
            if sum(sum(a[i - 1] for i in V) == 1 for a in roots) == 7:
                continue
            hs = list(components(I - S))
            core = [K for K in hs if angular(K, S)]
            if not core:
                total["defining"] += 1
                continue
            (K,) = core
            kind = angular(K, S)
            extra = [(word(H), word(parents(S, H))) for H in hs if H != K]
            if isinstance(kind, str):
                total["D"] += 1
                assert s in {"16", "167", "17", "67"}
                assert kind == ("d4" if s in {"16", "167"} else "d5")
                assert extra == ([("7", "6")] if s == "16" else [])
                continue
            n, groups = kind
            degrees = set(groups.values())
            if degrees <= {1, 2}:
                total["ordinary"] += 1
                ordinary[n, tuple(sorted(degrees))] += 1
                priv = Counter(int(q) for _, q in extra if len(q) == 1)
                links = [q for _, q in extra if len(q) > 1]
                if max(priv.values(), default=0) > 1:
                    assert s == "47" and priv == {4: 2}
                if links:
                    (q,) = links
                    (u,) = set(map(int, q)) & set(groups)
                    (v,) = set(map(int, q)) - set(groups)
                    assert priv[v] == 0
                    same = [i for i in groups if groups[i] == groups[u]]
                    if len(same) > 1:
                        assert s == "1257" and set(same) == {2, 5} and not priv
                    shared[s] = (u, v)
                continue
            total["other"] += 1
            assert (n, groups) == {
                "237": (4, {2: 1, 3: 1, 7: 3}),
                "1237": (4, {2: 1, 3: 1, 7: 3}),
                "126": (4, {1: 1, 2: 2, 6: 3}),
                "1267": (4, {1: 1, 2: 2, 6: 3}),
                "37": (5, {7: 1, 3: 3}),
                "137": (5, {7: 1, 3: 3}),
                "127": (5, {7: 1, 2: 3, 1: 4}),
                "27": (6, {7: 1, 2: 3}),
            }[s]
            assert extra == {"237": [("1", "3")], "126": [("7", "6")], "37": [("1", "3")]}.get(
                s, []
            )
    assert total == {"defining": 60, "ordinary": 31, "other": 8, "D": 4}
    assert shared == {"147": (4, 1), "1247": (4, 1), "157": (5, 7), "57": (5, 7), "1257": (5, 7)}
    print(total, "extra shared chains", shared)
    for case in ordinary:
        slopes(*case)


def slopes(n, kinds):
    """Every finite zero of affine entries gives a binary order column.

    Enumerate these columns via a row basis of exponent vectors. Two
    different zero points must have disjoint supports, tested directly.
    """
    sizes = [len(list(combinations(range(n), k))) for k in kinds]
    M = sp.Matrix(
        [
            [int(j == k) for j in kinds] + [int(j in tup) for j in range(n - 1)]
            for k in kinds
            for tup in combinations(range(n), k)
        ]
    )
    basis = M.T.rref()[1]
    N = M * M[list(basis), :].inv()
    rows = set()
    for v in product((0, 1), repeat=len(basis)):
        a = tuple(N * sp.Matrix(v))
        if set(a) <= {0, 1}:
            rows.add(a)
    for a in rows:
        parts = []
        off = 0
        for r in sizes:
            parts.append(set(a[off : off + r]))
            off += r
        if not any(len(z) == 2 for z in parts):
            continue
        assert all(len(z) == 2 for z in parts)
        for b in rows:
            if any(b) and not any(x * y for x, y in zip(a, b)):
                assert all(x + y == 1 for x, y in zip(a, b))


def heights():
    """Linear inequalities on full positive cones, using the inverse Cartan matrix."""

    def wt(j):
        return A[j - 1, :]

    def pos(s, row):
        vals = [row[int(j) - 1] for j in s]
        assert min(vals) >= 0 and max(vals) > 0, (s, vals)

    for h in (2, 3):
        pos("1237", wt(h) - wt(1))
    pos("126", 2 * wt(1) + wt(6) - 2 * wt(2))
    pos("1267", wt(1) + wt(6) - wt(2) - wt(7))
    pos("27", wt(2) - wt(7))
    pos("37", 3 * wt(7) - wt(3))
    pos("37", 3 * wt(3) - 4 * wt(7))
    for E in range(1, 5):
        for delta in (-1, 0, sp.Rational(1, 2)):
            z = (5 - E) * wt(7) + (5 - 3 * E - 5 * delta) * wt(3)
            pos("37", z if z[2] >= 0 else -z)
    for s, j in [("137", 3), ("127", 2)]:
        pos(s, 3 * wt(7) - wt(j))
        pos(s, 5 * wt(1) - 3 * wt(7) + wt(j))
        pos(s, 4 * wt(j) - 2 * wt(7))
    pos("137", 4 * wt(7) + 2 * wt(3) - 5 * wt(1))
    pos("17", 2 * wt(7) - wt(1))
    pos("67", 2 * wt(7) - wt(6))
    pos("67", 3 * wt(6) - 4 * wt(7))
    for s in ("16", "167"):
        pos(s, 2 * wt(1) - wt(6))
        pos(s, wt(6) - wt(1))
    pos("167", wt(1) + wt(6) - 2 * wt(7))


def balanced():
    # Rescale top letters by sqrt(m/2-1), clearing the scale in the equation.
    for m in (4, 6):
        u = sp.symbols("z:" + str(m))
        P = (m // 2 - 1) * sum(u) + sum(a * b * c for a, b, c in combinations(u, 3))
        signs = {z: 1 if j < m // 2 else -1 for j, z in enumerate(u)}
        assert P.subs(signs) == 0 and all(P.diff(z).subs(signs) == 0 for z in u)
        assert sp.hessian(P, u).subs(signs).det() != 0
        assert (m // 2 - 1) + sum(a * b for a, b in combinations(signs.values(), 2)) == -1


def d_faces():
    # Signed permutations reduce normal directions to sorted absolute
    # orders and two spin parities. Only their weak order matters.
    for n in (4, 5):
        vector = list(2 * sp.eye(n).row(i) for i in range(n))
        vector = vector + [-v for v in vector]
        spin = [sp.Matrix([tup]) for tup in product((-1, 1), repeat=n)]
        for parity in (-1, 1):
            terms = [w for w in spin if sp.prod(w) == parity]
            for d in combinations_with_replacement(range(n + 1), n):
                if max(d) == 0:
                    continue
                direction = sp.Matrix(d)

                def face(rows):
                    score = [(w * direction)[0] for w in rows]
                    seq = [w for w, a in zip(rows, score) if a == max(score)]
                    return sp.Matrix.vstack(*[u - seq[0] for u in seq])

                F = face(vector)
                G = face(terms)
                r, s = F.rank(), G.rank()
                assert F.rows == r + 1
                if G.rows != s + 1:
                    assert n == 5 and d[-2] == 0 and not r
                if sp.Matrix.vstack(F, G).rank() < r + s:
                    assert min(d) == max(d) and r == s == n - 1


if __name__ == "__main__":
    diagrams()
    heights()
    balanced()
    d_faces()
    print("PASS. Slope partitions, height inequalities, balanced Hessians and D faces.")
