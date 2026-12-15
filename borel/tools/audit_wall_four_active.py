"""Independent checks of the four-active E projection. Use Sage's Python.

The support and label audit is exhaustive. The finite-field tests below are
representative cross-checks by actual weight moments. This is not a rerun
of all modular exclusions.
"""

from itertools import combinations, product
from math import prod
from sage.all import (
    RootSystem,
    WeylCharacterRing,
    QQ,
    ZZ,
    GF,
    PolynomialRing,
    vector,
    matrix,
    identity_matrix,
)
import check_wall_four_active as primary
import check_wall_end_finish as end
import check_wall_local as local
import check_wall_four_extend as extend


def cartan(t, r):
    return matrix(ZZ, RootSystem([t, r]).cartan_type().cartan_matrix())


def opposite(C):
    # Move a negative regular vector to dominant and carry all columns.
    M = -identity_matrix(ZZ, C.nrows())
    while True:
        j = next((i for i, d in enumerate(M * vector([1] * C.nrows())) if d < 0), None)
        if j is None:
            return M
        M = M - C.column(j).column() * M.row(j).row()


def vertex(C, active):
    r = C.nrows()
    inactive = set(range(r)) - set(active)
    counts = []
    all_rows = []
    for i in active:
        S = {tuple(int(i == j) for j in range(r))}
        queue = list(S)
        while queue:
            a = queue.pop()
            for j in inactive:
                v = list(a)
                v[j] -= sum(b * c for b, c in zip(C[j], a))
                if tuple(v) not in S:
                    S.add(tuple(v))
                    queue.append(tuple(v))
        counts.append(len(S))
        all_rows.extend(S)
    if len(all_rows) == r and abs(matrix(all_rows).det()) == 1:
        return tuple(counts)


def checker_width(C):
    return C.inverse() * (identity_matrix(C.nrows()) + opposite(C))


def possible(C, K, rows):
    # Direct label boxes, no parity recursion. A candidate in an
    # uncovered range must exceed every end test. Use one global
    # bound per coordinate, then test every label in those boxes.
    r = sum(K)
    cap = []
    for j, k in enumerate(K):
        # Each transverse letter contributes the multiplicity of -1
        # on the corresponding edge. Omit a letter of largest order.
        c = []
        for parity in [0, 1]:
            orders = [1 - parity] * (k - 1)
            orders.extend(
                parity + int(j != i and C[j, i] != 0)
                for i in range(4)
                if i != j
                for _ in range(K[i])
            )
            c.append(sum(orders) - max(orders))
        cap.append(c)
    peak = [max(even - 2, odd - 1) for even, odd in cap]
    limits = [
        max(cap[j])
        + min(
            (sum(row[i] * peak[i] for i in range(4) if i != j) - 1) // row[j]
            for row in rows
        )
        for j in range(4)
    ]

    # Meet in the middle by computing the last two coordinates'
    # deficits once. This also admits equality in no offending row.
    def halves(a, b):
        for x in range(1, limits[a] + 1):
            for y in range(1, limits[b] + 1):
                u, v = cap[a][x % 2], cap[b][y % 2]
                yield (x, y), (u, v), tuple(
                    (u - x) * row[a] + (v - y) * row[b] for row in rows
                )

    right = list(halves(2, 3))
    for w, c, (a, b, d) in halves(0, 1):
        for z, e, (x, y, t) in right:
            if a + x > 0 and b + y > 0 and d + t > 0:
                yield w + z, c + e


def support_and_sizes():
    configs = list(primary.configs())
    assert len(configs) == 15
    counts = []
    for r in [6, 7, 8]:
        C = cartan("E", r)
        ends = [j for j in range(r) if list(C[j]).count(-1) == 1]
        W = 3 * checker_width(C)
        found = {I for I in combinations(range(r), 4) if vertex(C, I)}
        got = set()
        for rank, I, D, K, V in configs:
            if rank != r:
                continue
            got.add(tuple(sorted(I)))
            assert vertex(C, I) == K
            F = C[I, I]
            assert F == cartan("D" if D else "A", 4)
            rows = [[int(ZZ(W[i, j])) for j in I] for i in ends]
            assert sorted(rows) == sorted(primary.costs(r, I))
            expected = dict(possible(F, K, rows))
            seq = list(primary.cases(r, I, K, V))
            assert len(seq) == len(expected) and {w: b for w, _, b in seq} == expected
            counts.append(len(seq))
            # The end routine deletes node 1 or 2 (Bourbaki), even
            # if that node is active. Restrict the labels accordingly.
            assert max(max(q) for q in expected.values()) <= 12
            for is_D in [False, True]:
                order = list(range(r - 1, 0, -1)) if is_D else [0] + list(range(2, r))
                J = [order.index(i) for i in I if i in order]
                E = C[order, order]
                assert E == cartan("D" if is_D else "A", r - 1)
                assert vertex(E, J)
                for e in identity_matrix(ZZ, r - 1).rows():
                    assert sum(checker_width(E) * e) == end.width(e, is_D)
                # A rough signed 64-bit bound for the convolution.
                assert max(max(w) for w in expected) <= 43
                for M in (E, F):
                    assert max(checker_width(M) * vector([45] * M.nrows())) < 10000
            attachments(C, I, K, V)
            print("support", r, [i + 1 for i in I], len(seq), flush=True)
        assert got == found
    assert 322560 * 1021 * 10000**2 < 2**63
    print("exact label boxes", sum(counts), flush=True)


def demazure(typ, w):
    # A second weight construction for the larger faces. Compute
    # directly in deficit coordinates through the longest word.
    C = [tuple(map(int, r)) for r in cartan(typ, len(w)).rows()]
    a = [1] * len(w)
    M = {(0,) * len(w): 1}
    while any(x > 0 for x in a):
        i = next(j for j, x in enumerate(a) if x > 0)
        a = [x - a[i] * y for x, y in zip(a, C[i])]
        N = {}
        for v, m in M.items():
            n = w[i] - sum(x * y for x, y in zip(C[i], v))
            for s in range(n + 1) if n >= 0 else range(n + 1, 0):
                u = v[:i] + (v[i] + s,) + v[i + 1 :]
                N[u] = N.get(u, 0) + (m if n >= 0 else -m)
        M = {u: m for u, m in N.items() if m}
    assert min(M.values()) > 0
    return M


def weights(typ, w):
    if len(w) > 4:
        return demazure(typ, w)
    # Actual weight multiplicities in Sage's character ring. Split
    # off ambient type-A shifts by using only coroot pairings.
    n = len(w)
    A = WeylCharacterRing([typ, n], style="coroots")
    cor = A.space().simple_coroots()
    Ci = cartan(typ, n).inverse()
    H = {}
    for u, m in A(*w).weight_multiplicities().items():
        a = Ci * (
            vector(w) - vector([u.inner_product(cor[j]) for j in range(1, n + 1)])
        )
        a = tuple(int(ZZ(x)) for x in a)
        assert min(a) >= 0
        H[a] = int(m)
    assert H == demazure(typ, w)
    return H


def direct_matrix(M, p, c):
    n = len(c)
    T = PolynomialRing(GF(p), "t")
    N = max(map(sum, M)) + 1
    H = [[[0] * N for _ in range(n + 1)] for _ in range(n + 1)]
    for a, m in M.items():
        z = m * prod(pow(x, j, p) for x, j in zip(c, a)) % p
        h = sum(a)
        for i, x in enumerate(a + (1,)):
            for j, y in enumerate(a + (1,)):
                H[i][j][h] += z * x * y
    return matrix(T, n + 1, n + 1, lambda i, j: T(H[i][j]))


def moments(typ, w, p, c):
    return direct_matrix(weights(typ, w), p, c)


def extension(typ, p, c):
    # Retain all four active nodes in an actual end facet. Compare
    # its first omitted tail layer with the difference of characters.
    i = 4 if typ == "A" else 0
    j = 3 if typ == "A" else 0
    w = tuple(int(q != i) for q in range(5))
    M = weights(typ, w)
    H = direct_matrix(M, p, c)
    assert strip(H.det()) == end.determinant(w, typ == "D", p, c)
    c = c[:i] + c[i + 1 :]

    def cut(k):
        return {v[:i] + v[i + 1 :]: m for v, m in M.items() if v[i] == k}

    a = (1,) * 4
    assert cut(0) == demazure(typ, a)
    F = direct_matrix(cut(0), p, c)[4, 4]
    B = direct_matrix(cut(1), p, c)[4, 4]
    e = tuple(int(j == q) for q in range(4))
    h = tuple(1 + v for v in e)
    assert (
        B
        == F * direct_matrix(demazure(typ, e), p, c)[4, 4]
        - direct_matrix(demazure(typ, h), p, c)[4, 4]
    )
    print("actual end and first omitted layer", typ, w, len(M), flush=True)


def strip(f):
    t = f.parent().gen()
    while not f[0]:
        assert f
        f, r = f.quo_rem(t)
        assert not r
    return f


def triple(f):
    return int(f.degree()), int(f.leading_coefficient() / f[0]), int(f[1] / f[0])


def direct_signatures(f):
    # Enumerate actual polynomial divisors for the small samples.
    # This uses no recurrence on the three invariants.
    vectors = [[g**i for i in range(n + 1)] for g, n in f.factor()]
    assert prod(map(len, vectors)) <= 20000
    return {
        triple(prod(v)) for v in product(*vectors) if sum(g.degree() for g in v) <= 260
    }


def compare(typ, w, p, c):
    D = typ == "D"
    n = len(w)
    H = moments(typ, w, p, c)
    G = strip(H.det())
    assert G == end.determinant(w, D, p, c)
    if n != 4:
        print("direct end moments", typ, n, w, p, flush=True)
        return
    assert direct_signatures(G) == primary.sub(w, D, -1, p, c)
    F = H[4, 4]
    for j in range(4):
        e = tuple(int(k == j) for k in range(4))
        h = tuple(a + b for a, b in zip(e, w))
        layer = strip(F * moments(typ, e, p, c)[4, 4] - moments(typ, h, p, c)[4, 4])
        denominator = end.alt((0,) * 4, D, p, c)[4, 4]
        # Compare the full polynomial even before factorization.
        numerator = (
            end.alt(w, D, p, c)[4, 4] * end.alt(e, D, p, c)[4, 4]
            - end.alt(h, D, p, c)[4, 4] * denominator
        )
        assert numerator == layer * layer.parent().gen() * denominator**2
        assert direct_signatures(layer) == primary.sub(w, D, j, p, c)
    print("direct G and all layers", typ, w, p, flush=True)


def caps_and_signature():
    for typ in ["A", "D"]:
        C = cartan(typ, 4)
        B = checker_width(C)
        high = 0
        for w in product([1, 2], repeat=4):
            # Direct edge orders by polynomial division at minus one.
            t = PolynomialRing(QQ, "t").gen()
            orders = [[] for _ in range(5)]
            for j, l in enumerate(w):
                S = sum(t**i for i in range(l + 1))
                D = lambda g: t * g.derivative()
                W = S * D(D(S)) - D(S) ** 2
                G = W * prod(
                    S * (1 + t) ** int(C[i, j] < 0) for i in range(4) if i != j
                )
                V = [
                    S - t**l if i == j else S * (1 + t) ** int(C[i, j] < 0)
                    for i in range(4)
                ]
                for a, g in zip(orders, [G] + V):
                    z = 0
                    while not g(-1):
                        g = g.derivative()
                        z += 1
                    a.append(z)
            for cap in orders:
                high = max(high, sum(B * vector(cap)))
        assert high <= 260
        for p, c in primary.TESTS:
            for q in (
                [(0,) * 4]
                + [tuple(v) for v in identity_matrix(ZZ, 4).rows()]
                + [(3, 2, 1, 4)]
            ):
                e = B * vector(q)
                K = GF(p)
                top = prod(K(x) ** ZZ(i) for x, i in zip(c, e))
                assert primary.inv(tuple(map(int, q)), typ == "D", c, p) == (
                    sum(e),
                    int(top),
                    sum(x * i for x, i in zip(c, q)) % p,
                )
        print("maximum individual degree", typ, high, flush=True)


def attachments(C, I, K, V):
    # Rebuild all inactive chains and compare the multiset of transverse
    # attachments with the inputs in the A3 and D5 algorithms.
    r = C.nrows()
    chains = {}
    for i in I:
        path = [i]
        for u in path:
            path.extend(
                j for j in range(r) if C[u, j] == -1 and j not in path and j not in I
            )
        assert len(path) == K[I.index(i)]
        assert all(C[u, v] == -1 for u, v in zip(path, path[1:]))
        chains[i] = path

    def outside(order):
        out = []
        for path in chains.values():
            h = next((i for i, j in enumerate(path) if j not in order), len(path))
            if h == len(path):
                continue
            nb = [j for j, u in enumerate(order) if C[u, path[h]] == -1]
            assert len(nb) <= 1
            out.extend([(bool(h), nb[0] if nb else -1)] * (len(path) - h))
        return sorted(out)

    for P in I:
        if len(chains[P]) < 2:
            continue
        i = I.index(P)
        for B in I:
            if C[P, B] != -1:
                continue
            j = I.index(B)
            order = [chains[P][1], P, B]
            assert C[order, order] == cartan("A", 3)
            a, b = V[i] - K[j], V[j] - K[i]
            z = (
                [(True, 0)] * (K[i] - 2)
                + [(True, 2)] * (K[j] - 1)
                + [(False, 1)] * a
                + [(False, 2)] * b
            )
            z.extend([(False, -1)] * (r - 3 - len(z)))
            assert sorted(z) == outside(order)
    for order, z in extend.faces(I, K):
        order = list(order)
        assert C[order, order] == cartan("D", 5)
        assert outside(order) == sorted((True, j) for j in z)
        assert vertex(C[order, order], [order.index(i) for i in I])


def signature(w, C, c, p):
    e = checker_width(C) * vector(w)
    K = GF(p)
    return (
        int(sum(e)),
        int(prod(K(x) ** ZZ(i) for x, i in zip(c, e))),
        int(sum(x * i for x, i in zip(c, w)) % p),
    )


def local_A3():
    C = cartan("A", 3)
    assert sum(checker_width(C) * vector([0, 12, 12])) == 84
    for p, c in local.TESTS:
        # Compare complete modular candidate boxes from actual divisors.
        target = {
            (i, j): signature((0, i, j), C, c, p)
            for i, j in product(range(13), repeat=2)
        }
        for u, v in [(1, 2), (2, 1), (2, 3)]:
            w = (0, u, v)
            H = moments("A", w, p, c)
            F = H[3, 3]
            polys = [strip(H.det()), F]
            for j in [0, 2]:
                e = tuple(int(i == j) for i in range(3))
                h = tuple(x + y for x, y in zip(w, e))
                polys.append(
                    strip(F * moments("A", e, p, c)[3, 3] - moments("A", h, p, c)[3, 3])
                )
            for f, S in zip(polys, local.allowed(u, v, p, c)):
                divisors = direct_signatures(f)
                assert S == {v for v, t in target.items() if t in divisors}
            # Check actual layers in the larger diagrams. Attach at
            # either end by an inactive root, or at either active
            # node by another active root.
            for typ, i, on, j in [
                ("A", 0, 0, 0),
                ("A", 3, 0, 2),
                ("A", 3, 1, 2),
                ("D", 3, 1, 1),
            ]:
                h = w[:i] + (on,) + w[i:]
                M = demazure(typ, h)
                B = direct_matrix(
                    {x[:i] + x[i + 1 :]: m for x, m in M.items() if x[i] == 1}, p, c
                )[3, 3]
                e = tuple(int(a == j) for a in range(3))
                Q = F * moments("A", e, p, c)[3, 3]
                if on:
                    assert B == Q
                else:
                    Q -= moments("A", tuple(a + b for a, b in zip(w, e)), p, c)[3, 3]
                    assert B == Q
                    assert B.valuation() == (2 if j == 0 else 1)
        print("A3 projections and actual layers", p, flush=True)


def larger_D5():
    C = cartan("D", 5)
    p, c = extend.TESTS[0]
    for w in identity_matrix(ZZ, 5).rows():
        q = tuple(map(int, w))
        assert extend.invariant(q, p, c) == signature(q, C, c, p)
    # Retained inactive node at the short arm. Check both an
    # additional twin there and an ordinary twin.
    w = (1, 1, 1, 1, 0)
    H = moments("D", w, p, c)
    polys = {-1: strip(H.det())}
    for j in [0, 4]:
        e = tuple(int(a == j) for a in range(5))
        h = tuple(a + b for a, b in zip(w, e))
        polys[j] = strip(
            H[5, 5] * moments("D", e, p, c)[5, 5] - moments("D", h, p, c)[5, 5]
        )
    for j, f in polys.items():
        assert sorted([triple(g) + (int(n),) for g, n in f.factor()]) == sorted(
            extend.factors(w, p, c, j)
        )
    print("D5 retained inactive and both layer signatures", flush=True)


if __name__ == "__main__":
    local_A3()
    larger_D5()
    support_and_sizes()
    caps_and_signature()
    compare("A", (1, 2, 1, 1), 1009, (2, 3, 7, 11))
    compare("D", (2, 1, 1, 1), 1013, (5, 17, 37, 71))
    # A large divisor set is deliberately discarded by the main test.
    # Check that the truncation cannot exclude a candidate on this input.
    p, c = primary.TESTS[1]
    w = (1, 1, 1, 1)
    assert strip(direct_matrix(demazure("D", w), p, c).det()) == end.determinant(
        w, True, p, c
    )
    assert primary.sub(w, True, -1, p, c) is None
    extension("A", 1019, (13, 61, 19, 43, 71))
    extension("D", 1021, (3, 13, 31, 71, 11))
    compare("D", (0, 0, 1, 1, 1), 1009, (2, 3, 7, 11, 17))
