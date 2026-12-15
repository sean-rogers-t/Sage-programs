"""Independent E interior-triple checks under Sage's Python.

Use prime 173, full pencils and variations on their actual kernel spaces.
Indices here are the ordinary Bourbaki numbers. Pass --discover for a fresh
search, optionally followed by the ranks to include.
"""
from check_wall_field_three_sage import *

if not __debug__:
    raise RuntimeError("Run the certificate checks with assertions enabled.")
from sage.all import prod


# Pair and mirror in the order of the underlying adjacent slots,
# or mirror 0 for a longer path.
CHOICE = {
    6345: (3, 4, 1),
    7345: (4, 5, 2),
    7346: (3, 4, 1),
    7356: (5, 6, 4),
    7456: (4, 5, 2),
    8345: (4, 5, 2),
    8346: (4, 6, 0),
    8347: (3, 4, 1),
    8356: (5, 6, 4),
    8357: (3, 5, 0),
    8367: (6, 7, 5),
    8456: (4, 5, 2),
    8457: (4, 5, 2),
    8467: (4, 6, 0),
    8567: (5, 6, 4),
}


def initialize(table, I, choice, four=None, five=None):
    graph, L, roots, S = table
    r = S.nrows()
    i, j, pole = choice
    k = next(iter(set(I) - {i, j})) if four is None else four[0]
    (path,) = [
        x
        for x in paths(graph, I)
        if set(x[0]) == {i, j} and ((x[1] == [pole] and x[2][0] == [i]) if pole else len(x[1]) > 1)
    ]
    entries, c, E = data(table, I, path)
    words = path[-1]
    alpha = sum(S[i - 1] for i in path[1])
    tail = [1] if k == 3 else list(range(k + 1, r + 1))
    if four is not None:
        tail = list(set(I) - {i, j, k})
    if five is not None:
        k, *tail = five
    W = E.solve_right(S.inverse().matrix_from_columns([j - 1 for j in [k] + tail]))
    if five is not None:
        assert set(five) == set(I) - {i, j}
    else:
        assert not any(v in I for v in tail) if four is None else len(tail) == 1
    T = entries[0][1] - entries[1][1]
    assert not W.transpose() * T
    yall = matrix(QQ, [b * E for b, z in roots if b * E])

    def record(word):
        w = sum(orbit(L, I, word))
        # Orient each root using the paired signed coroot.
        B = []
        h = 0
        for b, z in roots:
            if not w.scalar(z):
                continue
            oriented = b if w.scalar(z) > 0 else -b
            if oriented * E:
                B.append(oriented * E)
            else:
                assert not h
                h = 1 if oriented == alpha else -1
                assert oriented == h * alpha
        return matrix(QQ, B), h

    base = list(map(record, words))
    layer = [
        [record([k] + word + extra) for word in words]
        for extra in ([[], [7]] if len(tail) == 2 and five is None else [[]])
    ]
    assert [bool(h) for B, h in base] == [True, True] + [False] * (len(base) - 2)
    end = "two_activations" if five is not None else False
    if four is not None:
        (h,) = list(graph.neighbors(k))
        if h in (i, j):
            end = True
        else:
            assert h not in I
            linear = set(graph.neighbors(h)) <= set(I)
            end = "linear" if linear else False
            if h in path[1][1:-1]:
                assert h == path[1][1]
                end = "middle1" if linear else "middle2"
    if end in ("middle1", "middle2"):
        assert layer[0][-1][1]
    else:
        assert all(
            [bool(h) for B, h in side]
            == ([True] * len(base) if pole in graph.neighbors(k) else [bool(h) for B, h in base])
            for side in layer
        )
    if len(layer) == 2:

        def diff(side):
            (A, a), (B, b) = side[0], side[2]
            d = Counter(map(tuple, A.rows()))
            d.subtract(map(tuple, B.rows()))
            assert all(not vector(QQ, q) * W for q, v in d.items() if v)
            return a, +d, -d

        assert diff(base) == diff(layer[0]) == diff(layer[1])
    special = (r, I) in [(8, (3, 4, 6)), (8, (4, 6, 7))]
    if four is not None:
        special = four[1]
    if five is not None:
        special = True
    if special:
        # Work in the actual dual space of the mirror, no coordinate deletion.
        P, Q, R = entries
        v = R[1] - P[1]
        w = Q[1] - R[1]
        assert not v.column(1) and not w.column(0)

        def lines(X):
            return Counter(tuple(z / next(t for t in z if t)) for z in X)

        def subspace(A, u):
            D = lines(A[0])
            D.subtract(lines(R[0]))
            assert sum(D.values()) == -1
            X = matrix(QQ, [q for q, b in D.items() if b])
            assert not X * W
            assert u in X.row_space()
            assert any(matrix(QQ, [u, z]).rank() == 1 for z in R[0])
            return X.row_space()

        A = subspace(P, v.column(0))
        B = subspace(Q, w.column(1))
        assert not A.intersection(B).dimension()
        assert (A + B).dimension() == r - 1 - W.ncols()
    change = (
        1
        if i in graph.neighbors(k) or pole in graph.neighbors(k)
        else (2 if j in graph.neighbors(k) else 0)
    )

    def mod(rows):
        return [(B.change_ring(F), h) for B, h in rows]

    return (
        mod(base),
        [mod(side) for side in layer],
        W.change_ring(F),
        [t.change_ring(F) for B, t in entries],
        yall.change_ring(F),
        special,
        change,
        end,
    )


def scalar(record, y):
    B, h = record
    return F(h or 1) / prod(B * y)


def verify_layer(z, y, N, n):
    base, layer, W, T, allroots, special, change, end = z
    if not all(allroots * y):
        return False
    a = [scalar(x, y) for x in base]
    if len(a) == 4:
        # Test the two binomials by gcd, including all primitive
        # powers at orders two and three.
        for d, j in [(2, 1), (3, 1), (3, 2)]:
            if (a[0] + a[1] * u**d).gcd(a[2] + a[3] * u**j).degree():
                return False
    if end == "two_activations":
        # Independently reconstruct the constrained form in the two
        # activated coordinates and verify constant determinant.
        X = W.solve_right(N)[:2, :]
        if not X.is_invertible():
            return False
        P = N * X.inverse()
        B = term(base[0][0], y)[2][1:, 1:]
        G = P.transpose() * B * P
        if not G[0, 0] * G[1, 1]:
            return False
        J = diagonal_matrix(F, [G[0, 0], -G[1, 1]])
        assert (u * G.change_ring(R) + J.change_ring(R)).det().degree() == 0
        return True
    if end is True:
        return bool(W.solve_right(n)[0])
    if end in ("middle1", "middle2"):
        B, h = layer[0][-1]
        _, g, M = term(B, y, True)
        if end == "middle1":
            return bool(W.solve_right(n)[0] * (g[1:] * n))
        return bool(n * M[1:, 1:] * n)

    def forms(side):
        return [scalar((B, h), y) * term(B, y, bool(h))[2][1:, 1:] for B, h in side]

    if len(layer) == 2:
        # Check the first nonzero rows after clearing the old
        # returning denominator and taking the z^b coefficient.
        rows = []
        for side in layer:
            P, Q, C, D = forms(side)
            assert not n * (a[2] * P - a[0] * C) * N
            if not n * P * n:
                return False
            rows.append(n * P * N)
        return matrix(F, rows).is_invertible()
    if end == "linear":
        b = [
            scalar((B, h), y) * (term(B, y, bool(h))[1][1:] * n) * W.solve_right(n)[0]
            for B, h in layer[0]
        ]
    else:
        b = [n * M * n for M in forms(layer[0])]
    if not all(b):
        return False
    if change:
        return True
    if len(a) == 3:
        return matrix(F, [a, b]).rank() == 2
    return bool(a[3] * b[0] - a[0] * b[3])


def contractions(z, y, poles):
    base, layer, W, T, allroots, special, change, end = z
    (U, g, H), (V, h, K) = poles
    regular = [term(B, y, False) for B, _ in base[2:]]
    if None in regular:
        return False
    rhs = [border(-1, j[1:]) for R, j, M in regular]
    D = H - K
    # At the limiting pencil the RHS annihilates even the Euler kernel.
    x = D.solve_right(rhs[0])
    val = x * rhs[-1]
    if not special:
        return bool(val)
    assert not val
    e = border(1, -y / F(U.nrows() + 1))
    assert not D * e
    # Differentiate the full linear solve, fixing the free Euler
    # coefficient by solvability of the first-order equation.
    good = 0
    for j in range(1, 7):
        a = vector(F, [j, 1])
        b, c, v = [border(0, t * a) for t in T]
        M = outer(g, b) + outer(b, g) - outer(h, c) - outer(c, h)
        if not e * M * e:
            continue
        w = x + e * ((e * v - e * M * x) / (e * M * e))
        assert D.solve_right(v - M * w) * rhs[0] + v * w == 2 * v * w - w * M * w
        deriv = 2 * v * w - w * M * w
        assert 2 * (y * ((T[0] - T[1]) * a)) * deriv == 4 * (y * (v - b)[1:]) * (y * (v - c)[1:])
        good += 1
    return good >= 3


def crossings(z, y, poles):
    base, layer, W, T, allroots, special, change, end = z
    (U, g, H), (V, h, K) = poles
    D = H - K
    t = W.ncols()
    if D.rank() != H.nrows() - t - 1:
        return
    c = g[1:] * W
    if not c:
        return
    Z = W * c.row().right_kernel_matrix().transpose()
    G = Z.transpose() * H[1:, 1:] * Z
    A = c.row().stack(W)
    assert not D * A
    C = A.transpose() * H * A
    e = border(1, -y / F(U.nrows() + 1))
    assert not D * e
    v = y * (T[0] - T[1])
    if not v:
        return
    basis = identity_matrix(F, len(y)).rows()

    def variation(p):
        M = derivative(U, g, p)
        c1 = (U * p) * (U * W)
        B = matrix(F, A.nrows(), A.ncols())
        B[0, :] = c1.row()
        return M, c1, A.transpose() * M * A + B.transpose() * H * A + A.transpose() * H * B

    if C.is_invertible():
        w = e - A * C.solve_right(A.transpose() * H * e)
        if not w * H * w:
            # Derivative on projected Euler, with varying projection
            # obtained by differentiating Cx=A^t H e.
            x = C.solve_right(A.transpose() * H * e)
            assert any(x * variation(p)[2] * x - 2 * variation(p)[1] * x * (H * e)[0] for p in basis)
            q = []
            for j in range(2):
                b, c0 = [border(0, t.column(j)) for t in T[:2]]
                q.append(w * (outer(g, b) + outer(b, g) - outer(h, c0) - outer(c0, h)) * w)
            assert vector(F, q) == 2 * v / F(U.nrows() + 1) ** 2
            yield "euler", v
        if G.nullity() == 1:
            n = Z * G.right_kernel().basis()[0]
            x = W.solve_right(n)

            def varying(p):
                M, c1, _ = variation(p)
                dx = c.row().solve_right(vector(F, [-c1 * x]))
                return n * M[1:, 1:] * n + 2 * (W * dx) * H[1:, 1:] * n

            if any(varying(p) for p in basis) and contractions(z, y, poles) and verify_layer(z, y, Z, n):
                yield "last", v
    elif C.nullity() == 1 and G.is_invertible():
        n = C.right_kernel().basis()[0]
        if any(n * variation(p)[2] * n for p in basis) and contractions(z, y, poles):
            yield "regular", v


def certify(z, trials):
    base, layer, W, T, allroots, special, change, end = z
    d = (T[0] - T[1]).rank()
    t = W.ncols()
    fixed = {}
    checks = {k: [] for k in ["euler", "regular", "last"]}
    for trial in trials:
        rng = Random(4597 + trial)
        y = vector(F, [rng.randrange(1, p) for _ in range(W.nrows())])
        poles = [term(B, y) for B, h in base[:2]]
        if None in poles:
            continue
        (U, g, H), (V, h, K) = poles
        if not K.is_invertible():
            continue
        if not H.is_invertible():
            if H.nullity() == 1:
                n = H.right_kernel().basis()[0]
                if n * K * n and n * derivative(U, g, n[1:]) * n:
                    fixed.setdefault("zero", trial)
            continue
        for key, v in crossings(z, y, poles):
            rows0 = checks[key]
            if matrix(F, [w for i, w in rows0] + [v]).rank() > len(rows0):
                rows0.append((trial, v))
        if len(fixed) == 4:
            if min(map(len, checks.values())) == d:
                break
            continue
        if all(k in fixed for k in ["cycle", "swap", "fix"]):
            continue
        f = (H.change_ring(R) + u * K.change_ring(R)).det()
        f, rem = f.quo_rem((1 + u) ** (t + 1))
        assert not rem
        if not f(-1) or not f.is_squarefree():
            continue
        typ = sorted(g.degree() for g, m in f.factor())
        if typ == [f.degree()]:
            fixed.setdefault("cycle", trial)
        if [j for j in typ if j % 2 == 0] == [2]:
            fixed.setdefault("swap", trial)
        if typ == [1, f.degree() - 1]:
            x = f.roots()[0][0]
            n = (H + x * K).right_kernel().basis()[0]
            assert not n[0]
            if third(U, n[1:]) + x * third(V, n[1:]):
                fixed.setdefault("fix", trial)
    assert len(fixed) == 4 and min(map(len, checks.values())) == d, (fixed, checks)
    return sorted(set(fixed.values()) | {i for rows0 in checks.values() for i, v in rows0})


SEEDS = {
    6345: [1, 3, 21, 138, 336, 484],
    7345: [0, 1, 8, 14, 77, 338, 782],
    7346: [1, 2, 5, 43, 119, 446, 612],
    7356: [0, 1, 2, 16, 68, 77, 340],
    7456: [0, 4, 6, 97, 116, 219, 326],
    8345: [1, 7, 8, 211, 213, 224, 421],
    8346: [1, 3, 4, 77, 148, 292, 453, 717, 836, 1092],
    8347: [1, 3, 8, 10, 35, 118, 378],
    8356: [4, 5, 7, 103, 111, 216, 294],
    8357: [3, 5, 8, 13, 15, 256, 338, 352, 398, 564],
    8367: [1, 4, 19, 21, 28, 868, 1129],
    8456: [1, 4, 8, 108, 161, 455, 785],
    8457: [1, 3, 7, 125, 171, 189, 269],
    8467: [3, 5, 35, 42, 138, 142, 153, 185, 330, 529],
    8567: [1, 5, 8, 62, 171, 176, 545],
}

if __name__ == "__main__":
    for r in list(map(int, [v for v in sys.argv[1:] if not v.startswith("--")])) or [6, 7, 8]:
        table = setup(r)
        for I in combinations(range(3, r), 3):
            idx = int(str(r) + "".join(map(str, I)))
            compact_rank(table, I)
            z = initialize(table, I, CHOICE[idx])
            seeds = range(16000) if "--discover" in sys.argv else SEEDS[idx]
            print(idx, ":", certify(z, seeds), ",", sep="", flush=True)
