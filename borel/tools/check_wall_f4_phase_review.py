"""Independent finite tests for F4 phase rectangles and mirrors, in Sage.

Use different finite fields and actual finite-field polynomial factorization.
Differentiate reciprocal products by the product rule, and obtain cubic
directional derivatives by univariate Taylor coefficients.
"""
from random import Random
from collections import Counter
from sage.all import GF, ZZ, matrix, vector, PolynomialRing, RootSystem, gcd, prod

root = RootSystem(["F", 4]).root_lattice()
simple = root.simple_reflections()
A = root.cartan_type().cartan_matrix()


def words(i, j):
    return [[i], [i, j], [], [j]]


def act(t, word):
    for j in word:
        t = simple[j](t)
    return tuple(t[k] for k in range(1, 5))


def lists(i, j):
    wts = []
    for k in [i, j]:
        wts.append(
            sum(
                root.simple_roots()[l] * ZZ(A.inverse()[l - 1, k - 1])
                for l in range(1, 5)
            )
        )
    Bs = [b for b in root.positive_roots() if b[i] or b[j]]
    return [
        ([act(b, w) for b in Bs], matrix(ZZ, [act(t, w) for t in wts]).transpose())
        for w in words(i, j)
    ]


def jet(B, y):
    K = y.base_ring()
    n = len(y)
    # Differentiate the denominator by multiplication, then invert.
    f = K(1)
    V = vector(K, n)
    H = matrix(K, n, n)
    for b in B:
        l = b * y
        if not l:
            raise ZeroDivisionError
        H = l * H + V.column() * b.row() + b.column() * V.row()
        V = l * V + f * b
        f *= l
    return 1 / f, -V / f, (2 * V.column() * V.row() / f - H) / f


def cube(B, y, n):
    t = PolynomialRing(y.base_ring(), "t").gen()
    v = prod((b * y + t * (b * n)) / (b * y) for b in B)
    return 6 * v.inverse_mod(t**4)[3]


def directions(data, K, y):
    y = vector(K, y)
    jets = [jet([vector(K, b) for b in B], y) for B, T in data]
    vals = [p[2].solve_right(T.change_ring(K)) for p, (_, T) in zip(jets, data)]
    assert any((v - vals[0]).augment(y.column()).rank() == 3 for v in vals[1:])


def rectangle(i, j):
    K = GF(263)
    rng = Random(13 + i)
    data = lists(i, j)
    B = [[vector(K, b) for b in p[0]] for p in data]
    T = [p[1].change_ring(K) for p in data]
    R = PolynomialRing(K, names="x,z")
    x, z = R.gens()
    t = PolynomialRing(K, "t").gen()
    for trial in range(300):
        y = vector(K, [rng.randrange(1, K.order()) for _ in range(4)])
        try:
            J = [jet(b, y) for b in B]
        except ZeroDivisionError:
            continue
        if any(not v[2].det() for v in J):
            continue
        directions(data, K, y)
        at = [x, x * z, R.one(), z]
        a = [c * m for c, (m, _, _) in zip(at, J)]
        M = sum(c * H.change_ring(R) for c, (_, _, H) in zip(a, J))
        f = M.det()
        if not all(
            any(e == 1 and g[0] for g, e in b.factor()) for b in (f(t, 0), f(0, t))
        ):
            continue
        G = sum(a)
        if (i, j) == (1, 4):
            D = f
        else:
            D, rem = f.quo_rem(G)
            assert not rem
            if len(list(G.factor())) != 1:
                continue
            # Search transverse smooth crossings by evaluation on the first curve.
            rows = []
            for u in K:
                r = G(u, t)
                if not u or r.degree() != 1:
                    continue
                v = -r[0] / r[1]
                if not v or D(u, v):
                    continue
                if not (
                    G.derivative(x)(u, v) * D.derivative(z)(u, v)
                    - G.derivative(z)(u, v) * D.derivative(x)(u, v)
                ):
                    continue
                V = M.apply_map(lambda f: f(u, v)).change_ring(K).right_kernel()
                if V.dimension() != 1:
                    continue
                n = V.basis()[0]
                rows.append(
                    sum(c(u, v) * (n * g) * (n * L) for c, (_, g, _), L in zip(a, J, T))
                )
            if len(rows) < 2 or matrix(rows).rank() != 2:
                continue
        assert [(g.degrees(), e) for g, e in D.factor()] == [(D.degrees(), 1)]
        for u in range(1, 120):
            for v, e in D(K(u), t).roots():
                if not v or e != 1 or not f.derivative(z)(K(u), v):
                    continue
                n = (
                    M.apply_map(lambda f: f(K(u), v))
                    .change_ring(K)
                    .right_kernel()
                    .basis()[0]
                )
                if not sum(c(K(u), v) * cube(L, y, n) for c, L in zip(a, B)):
                    continue
                print("rectangle", i, j, list(y), flush=True)
                return
    raise AssertionError((i, j))


def project(i, j, k):
    data = lists(i, j)
    B = []
    for l, (roots, T) in enumerate(data):
        D = [b[: k - 1] + b[k:] for b in roots]
        signs = [b[k - 1] for b, c in zip(roots, D) if not any(c)]
        assert signs == ([1] if l < 2 else [])
        B.append([c for c in D if any(c)])

    def norm(c):
        sign = 1 if next(x for x in c if x) > 0 else -1
        return tuple(sign * x // gcd(c) for x in c)

    f = Counter(map(norm, B[0]))
    f.subtract(map(norm, B[1]))
    assert 1 in [abs(x) for x in f.values()]
    return B


def scaled(J):
    out = []
    for l, (a, g, H) in enumerate(J):
        M = matrix(g.base_ring(), 4, 4)
        M[1:, 1:] = H
        if l < 2:
            M[0, 0] = 2
            M[1:, 0] = -g.column()
            M[0, 1:] = -g.row()
        out.append(a * M)
    return out


def pairtype(f):
    if f.degree() != 3 or not f.is_squarefree():
        return ()
    return tuple(sorted(g.degree() for g, e in f.factor()))


def adjacent(i, j, k):
    K = GF(263)
    t = PolynomialRing(K, "t").gen()
    data = lists(i, j)
    directions(data, K, [2, 3, 5, 7])
    B = [[vector(K, b) for b in L] for L in project(i, j, k)]
    rng = Random(30 + i + j)
    first = set()
    second = set()
    flags = set()
    for trial in range(8000):
        y = vector(K, [1, rng.randrange(K.order()), rng.randrange(K.order())])
        try:
            J = [jet(L, y) for L in B]
        except ZeroDivisionError:
            continue
        _, g, H = J[0]
        _, h, L = J[1]
        if not L.det():
            continue
        if not H.det():
            V = H.right_kernel()
            if V.dimension() == 1:
                n = V.basis()[0]
                if n * L * n and cube(B[0], y, n):
                    flags.add("zero")
                    zero = list(y)
            continue
        if (
            not {"cubic", "corner"} <= flags
            or not {(3,), (1, 2)} <= first
            or (abs(i - j) == 1 and i + j != 5 and not {(3,), (1, 2)} <= second)
        ):
            M = scaled(J)
            f = (H + t * L).det()
            if f(-1):
                first.add(pairtype(f))
            for u, e in f.roots():
                if not u or u == -1 or e != 1:
                    continue
                n = (H + u * L).right_kernel().basis()[0]
                if cube(B[0], y, n) + u * cube(B[1], y, n):
                    flags.add("cubic")
            E = M[2][1:, 1:]
            F = M[3][1:, 1:]
            h0 = g - h
            q = h0 * (E + t * F).adjugate() * h0
            if q[0] and q[1]:
                flags.add("corner")
            if i + j != 5:
                assert E == -F
                second.add(pairtype((M[0] + M[1] + t * M[2]).det()))
        if (
            len(flags) == 3
            and {(3,), (1, 2)} <= first
            and (i + j == 5 or {(3,), (1, 2)} <= second)
        ):
            print("adjacent", i, j, "zero at", zero, flush=True)
            return
    raise AssertionError((i, j, first, second, flags))


def cyclic(d):
    p = next(
        ZZ(1 + l * d)
        for l in range(8, 500, 2)
        if 1 + l * d > 400 and ZZ(1 + l * d).is_prime()
    )
    K = GF(p)
    rng = Random(914 + d)
    z = K.multiplicative_generator() ** ((p - 1) // d)
    assert z.multiplicative_order() == d
    t = PolynomialRing(K, "t").gen()
    B = [[vector(K, b) for b in L] for L in project(2, 3, 1)]
    pairs = {(z, z**j): set() for j in range(d) if j != 1}
    pairs[1, z] = set()
    for trial in range(300):
        y = vector(K, [rng.randrange(1, p) for _ in range(3)])
        try:
            M = scaled([jet(L, y) for L in B])
        except ZeroDivisionError:
            continue
        for a, b in list(pairs):
            f = (M[0] + a * M[1] + t * (M[2] + b * M[3])).det()
            pairs[a, b].add(pairtype(f))
            if {(3,), (1, 2)} <= pairs[a, b]:
                del pairs[a, b]
        if not pairs:
            print("cyclic", d, p, flush=True)
            return
    raise AssertionError((d, p, pairs))


if __name__ == "__main__":
    for i, j in [(1, 4), (1, 3), (2, 4)]:
        rectangle(i, j)
    for i, j, k in [(2, 1, 3), (3, 4, 2), (2, 3, 1)]:
        adjacent(i, j, k)
    orders = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    assert prod(orders) > 200 * 3 * 5200**2
    for d in orders:
        cyclic(d)
