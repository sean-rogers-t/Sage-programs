"""Exact checks for the remaining interior E triples."""
from check_wall_field_three_cert import *

if not __debug__:
    raise RuntimeError("Run the certificate checks with assertions enabled.")


def cols(A, idx):
    return [[row[j] for j in idx] for row in A]


def block(A, idx):
    return cols([A[j] for j in idx], idx)


def bil(A, x, y):
    return dot(matvec(A, x), y)


def inv(A):
    n = len(A)
    A = [[x % p for x in row] + [int(j == i) for j in range(n)] for i, row in enumerate(A)]
    for i in range(n):
        k = next((j for j in range(i, n) if A[j][i]), None)
        if k is None:
            return
        A[k], A[i] = A[i], A[k]
        q = pow(A[i][i], -1, p)
        A[i] = [x * q % p for x in A[i]]
        for j in range(n):
            if j != i:
                A[j] = vec(A[j], -A[j][i], A[i])
    return [row[n:] for row in A]


def unit(n, j):
    return [int(i == j) for i in range(n)]


def interior(r, I, o):
    edge, path, words, extra = o
    B, W, k = project_data(r, I, o)
    node = next(i for i in I if i not in edge)
    u = 0 if node == 2 else r - 1
    assert node in [2, r - 2] or (r, I, node) == (8, (3, 4, 5), 5)
    u -= int(u > path[0])
    free = [k, u] if (r, I) != (8, (3, 4, 5)) else [k, u - 1, u]
    return layer_data(r, I, o, node, free, B, W)


def layer_data(r, I, o, node, free, B, W):
    """Oriented projected roots at the base and at each new vertex."""
    edge, path, words, extra = o
    A = cartan_E(r)
    v = tuple(sum(int(q == i) for i in I) for q in range(r))
    alpha = tuple(int(q in path) for q in range(r))

    def restrict(z):
        return [z[i] - z[path[0]] * alpha[i] for i in range(r) if i != path[0]]

    def root_data(word):
        w = list(v)
        for j in word:
            w = [a - w[j] * int(b) for a, b in zip(w, A[:, j])]
        B0 = []
        for b in roots(r):
            pairing = sum(x * y for x, y in zip(b, w))
            if pairing:
                B0.append(b if pairing > 0 else tuple(-x for x in b))
        pole = any(t == alpha or t == tuple(-x for x in alpha) for t in B0)
        sign = 1 if alpha in B0 or not pole else -1
        return [restrict(z) for z in B0 if sum(abs(x) for x in restrict(z))], pole, sign

    old = [root_data(w) for w in words + extra]
    new = [root_data([node] + w) for w in words + extra]
    if len(path) == 1:
        i, j = words[1]
        change = 1 if A[node, i] else (2 if A[node, j] else 0)
        if A[node, path[0]]:
            change = 1
    else:
        i, j = edge
        change = 1 if A[node, i] else (2 if A[node, j] else 0)
    plus = []
    if len(free) == 3 and len(I) == 3:
        assert change == 2
        plus = [root_data([node] + w + [6]) for w in words + extra]

        def ratio(X):
            assert X[0][2] == X[2][2]
            D = Counter(map(tuple, X[0][0]))
            D.subtract(map(tuple, X[2][0]))
            assert all(not any(b[i] for i in free) for b, m in D.items() if m)
            return +D, -D

        assert ratio(old) == ratio(new) == ratio(plus)
    return B, W, free, old, new, change, plus, [restrict(v) for v in roots(r) if v != alpha]


def proj(A, n, free):
    out = [0] * len(A)
    for i, j in enumerate(free):
        out[j] = n[i]
    return out


OPTIONS = {
    6234: 0,
    7234: 2,
    7235: 0,
    7245: 1,
    7345: 0,
    8234: 2,
    8235: 3,
    8236: 0,
    8245: 1,
    8246: 0,
    8256: 1,
    8345: 0,
    8346: 0,
    8356: 0,
    8456: 0,
}


def rootprod(t, y):
    R, pole, sign = t
    for b in R:
        sign = sign * pow(dot(b, y), -1, p) % p
    return sign


def transverse(data, y, terms, T, mode, special, end=False):
    B, W0, free, old, new, change, plus, ambient = data
    (W, g, H), (V, h, L) = terms
    N = len(W) + 1
    f = len(free)
    rows = [j for j in range(len(y)) if j not in free]
    D = gram(W)
    E = gram(V)
    # C below is B in the note. A below is the metric called C there.
    C = block(combine(D, -1, E), rows)
    if not det(C):
        return
    A = block(H, free)
    c = [g[j] for j in free]
    if not c[0]:
        return
    Z = [proj(y, vec(unit(f, j), -c[j] * pow(c[0], -1, p), unit(f, 0)), free) for j in range(1, f)]
    G = [[bil(H, q, v) for v in Z] for q in Z]

    def slope(m, q):
        return (dot(g, m) * bil(D, m, q) - sum(dot(w, q) * dot(w, m) ** 2 for w in W)) % p

    if mode == "euler":
        if not det(A):
            return
        m = proj(y, matvec(inv(A), c), free)
        if ((N + 1) * dot(g, m) - N) % p:
            return
        if not any((bil(D, m, q) - slope(m, q)) % p for q in [unit(len(y), j) for j in range(len(y))]):
            return
    elif mode == "regular":
        if det(A) or not det(G):
            return
        m = kernel(A)
        if m is None:
            return
        m = proj(y, m, free)
        if not any(slope(m, unit(len(y), j)) for j in range(len(y))):
            return
    else:
        if not det(A) or det(G):
            return
        q = kernel(G)
        if q is None:
            return
        n = [dot(q, a) for a in zip(*Z)]
        assert dot(g, n) == 0 and not quadratic(H, n)

        # Differentiate the constrained norm on this null direction.
        def moving(v):
            return (slope(n, v) - bil(D, n, v) * pow(c[0], -1, p) * matvec(D, n)[free[0]]) % p

        if not any(moving(unit(len(y), j)) for j in range(len(y))):
            return
    if mode != "euler":
        try:
            a = [rootprod(t, y) for t in old]
            reg = [moment(t[0], y)[1] for t in old[2:]]
            vv = [[(z[j] - (g[j] + h[j]) * pow(2, -1, p)) % p for j in rows] for z in reg]
            assert all(dot(v, [y[j] for j in rows]) == p - 1 for v in vv)
            if special:
                assert len(vv) == 1 and not quadratic(inv(C), vv[0])
            elif not bil(inv(C), vv[0], vv[-1]):
                return
            if mode == "last":
                if not all(dot(v, y) for v in ambient):
                    return
                if len(old) == 4:
                    x = -a[0] * pow(a[1], -1, p)
                    z = -a[2] * pow(a[3], -1, p)
                    if any((pow(x, b, p) - pow(z, d, p)) % p == 0 for d, b in [(2, 1), (3, 1), (3, 2)]):
                        return
                # Additional cases for the four-label checker use the exact
                # exponential ratio or the first-order derivative of an
                # affine leading ratio. See WALL_FIELD_FOUR.md.
                if end == "two_activations":
                    # The last free coordinate is eliminated by c. In the
                    # other two coordinates the radical must have both
                    # entries nonzero (WALL_FIELD_E6_COMPLETE.md).
                    if not c[2] or not n[free[0]] or not n[free[1]]:
                        return
                elif end is True:
                    assert change
                    if not n[free[0]]:
                        return
                elif end in ("middle1", "middle2"):
                    assert new[-1][1] and not old[-1][1]
                    _, v, M = moment(new[-1][0], y)
                    if end == "middle1":
                        if not n[free[0]] or not dot(v, n):
                            return
                    elif not quadratic(M, n):
                        return
                elif plus:
                    table = []
                    for rr in [new, plus]:
                        HH = [moment(t[0], y)[2] for t in rr]
                        table.append([bil(HH[0], n, v) for v in Z])
                    if not det(table) or not all(matvec(table, q)):
                        return
                else:
                    if end == "linear":
                        if not n[free[0]]:
                            return
                        b = [rootprod(t, y) * dot(moment(t[0], y)[1], n) % p for t in new]
                    else:
                        b = [rootprod(t, y) * quadratic(moment(t[0], y)[2], n) % p for t in new]
                    if not all(b):
                        return
                    if (
                        not change
                        and len(old) == 3
                        and not any((a[0] * w - b[0] * v) % p for v, w in zip(a, b))
                    ):
                        return
                    if not change and len(old) == 4 and not (a[3] * b[0] - b[3] * a[0]) % p:
                        return
        except ValueError:
            return
    v = [dot(t, y) for t in T]
    return v if any(v) else None


def test(data, trials, special, end=False):
    B, W0, free, old, new, change, plus, ambient = data
    T = W0[0] - W0[1]
    d = T.rank()
    assert d in (1, 2)
    if d == 1:
        assert T[:, 0] == T[:, 1]
    T = red(T[:, list(T.rref()[1])]).T.tolist()
    r = len(T[0])
    found = {}
    rows = {k: [] for k in ["euler", "regular", "last"]}
    m = r - len(free)
    assert m >= 2 and linear_factor(B)
    for trial in trials:
        rng = Random(trial)
        y = [rng.randrange(1, p) for _ in range(r)]
        try:
            terms = [moment(b, y) for b in B[:2]]
            (W, g, H), (V, h, K) = terms
        except ValueError:
            continue
        D = gram(W)
        E = gram(V)
        L = combine(D, -1, E)
        assert all(not any(L[k]) and g[k] == h[k] for k in free)
        if not det(K):
            continue
        if not det(H):
            n = kernel(H)
            if n and quadratic(K, n) and cubic(W, n):
                found.setdefault("zero", trial)
            continue
        for key, R0 in rows.items():
            if len(R0) >= d:
                continue
            v = transverse(data, y, terms, T, key, special, end)
            if v and (not R0 or det([v, R0[0][1]])):
                R0.append((trial, v))
        if len(found) == 4 and min(map(len, rows.values())) >= d:
            break
        if all(x in found for x in ("r", "r-1", "swap")):
            continue
        f = poly(H, K)
        z = f.gens[0]
        f = f.exquo(S.Poly((z + 1) ** len(free), z, modulus=p))
        if f.degree() != m or not f.is_sqf or not f.eval(-1):
            continue
        fac = f.factor_list()[1]
        typ = sorted(t.degree() for t, e in fac)
        if typ == [m]:
            found.setdefault("r", trial)
        if typ == [1, m - 1]:
            u = -int(next(t.monic().nth(0) for t, e in fac if t.degree() == 1))
            n = kernel(combine(H, u, K))
            if (cubic(W, n) + u * cubic(V, n)) % p:
                found.setdefault("r-1", trial)
        if [x for x in typ if not x % 2] == [2]:
            found.setdefault("swap", trial)
    assert len(found) == 4 and min(map(len, rows.values())) >= d, (found, rows)
    return sorted(set(found.values()) | {i for v in rows.values() for i, w in v})


def split_projector(B, W, free):
    def lines(X):
        return Counter(tuple(S.Rational(u, next(v for v in b if v)) for u in b) for b in X)

    P, Q, R = map(lines, B)
    v, w = (W[2] - W[0])[:, 0], (W[1] - W[2])[:, 1]
    assert (W[2] - W[0])[:, 1].is_zero_matrix and (W[1] - W[2])[:, 0].is_zero_matrix

    def matrix(X, Y, t):
        assert sum((Y - X).values()) - sum((X - Y).values()) == 1
        M = S.Matrix(list(X - Y) + list(Y - X))
        assert M.col_join(t.T).rank() == M.rank()
        assert M[:, free].is_zero_matrix
        assert tuple(t) in Y or tuple(-t) in Y
        return M

    A = matrix(P, R, v)
    C = matrix(Q, R, w)
    assert A.rank() + C.rank() == A.col_join(C).rank() == len(v) - len(free)


WITNESSES = {
    6234: [0, 5, 153, 174, 186, 248],
    7234: [0, 1, 5, 107, 145, 204, 855],
    7235: [0, 1, 6, 24, 108, 545, 612],
    7245: [2, 5, 10, 13, 50, 257, 1050],
    7345: [0, 1, 2, 197, 408, 883, 993],
    8234: [0, 4, 31, 75, 246, 499, 910],
    8235: [1, 6, 10, 130, 566, 656, 729, 771, 911, 3518],
    8236: [1, 5, 17, 43, 162, 644, 918],
    8245: [2, 4, 8, 223, 683, 746, 1160],
    8246: [0, 2, 6, 177, 209, 359, 395, 482, 534, 1251],
    8256: [0, 2, 6, 63, 106, 235, 301],
    8345: [0, 2, 5, 51, 89, 241, 473],
    8346: [2, 12, 19, 115, 133, 169, 191],
    8356: [6, 10, 11, 148, 176, 181, 222, 622, 1033, 1047],
    8456: [2, 7, 11, 121, 270, 314, 494],
}

if __name__ == "__main__":
    assert S.isprime(p)
    for r in list(map(int, [v for v in sys.argv[1:] if not v.startswith("--")])) or [6, 7, 8]:
        for I in combinations(range(2, r - 1), 3):
            t = int(str(r) + "".join(map(str, I)))
            o = list(candidates(r, I))[OPTIONS[t]]
            rank_test(r, I)
            data = interior(r, I, o)
            if t in (8235, 8356):
                split_projector(*data[:3])
            trials = range(12000) if "--discover" in sys.argv else WITNESSES[t]
            print(t, ":", test(data, trials, t in (8235, 8356)), ",", sep="", flush=True)
