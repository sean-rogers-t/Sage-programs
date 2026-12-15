"""Minuscule fixed points and independent E8 angular tests. Use sage -python."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import factorial

from sage.all import (
    QQ,
    ZZ,
    GF,
    CyclotomicField,
    PolynomialRing,
    PowerSeriesRing,
    matrix,
    vector,
    prod,
)


def cartan(edges, k):
    M = matrix(ZZ, k, k, lambda i, j: 2 if i == j else 0)
    for i, j in edges:
        M[i - 1, j - 1] = M[j - 1, i - 1] = -1
    return M


def orbit(reflect, seed):
    todo = [seed]
    out = set(todo)
    while todo:
        w = todo.pop()
        for v in reflect(w):
            if v not in out:
                out.add(v)
                todo.append(v)
    return sorted(out)


def system(k):
    if k == "spin":
        return cartan([(1, 2), (2, 3), (3, 4), (3, 5)], 5), 4
    if k == "min":
        return cartan([(1, 3), (2, 4), (3, 4), (4, 5), (5, 6)], 6), 5
    m, a = k
    return cartan([(i, i + 1) for i in range(1, m - 1)], m - 1), a - 1


def fixed_points(k, v=None):
    """Return radial frequency, pole exponent, regular shift and tangent data."""
    C, i = system(k)
    d = C.nrows()

    def unit(i):
        return tuple(int(j == i) for j in range(d))

    def root_reflect(w):
        for j, n in enumerate(C * vector(w)):
            if n:
                yield tuple(a - n * b for a, b in zip(w, unit(j)))

    def weight_reflect(w):
        for j, n in enumerate(w):
            if n:
                yield tuple(vector(w) - n * C.column(j))

    weights = orbit(weight_reflect, unit(i))
    roots = orbit(root_reflect, unit(0))
    # Identity jets: choose a regular direction not conjugate to its negative.
    if v is None:
        X = C.inverse() * vector([4] * d) + vector(unit(i))
    else:
        assert k == "spin"
        X = C.inverse() * vector(
            [2 * (b - c) for b, c in zip(v, v[1:])] + [2 * sum(v[-2:])]
        )
    assert all(ZZ(x) > 0 for x in C * X)
    if isinstance(k, tuple):
        m, a = k
        radial = m * C.inverse().column(0)
    else:
        m, a = 1, 0
        radial = vector(max(roots, key=sum))

    def data(w, base):
        s = ZZ(w * radial)
        p = ZZ((s + a * base) / m)
        assert -2 <= p <= 2
        return s, p, ZZ(w * X)

    terms = []
    for eta in weights:
        omega = vector(eta)
        tangent = [data(C * vector(b), 0) for b in roots if omega * vector(b) == 1]
        terms.append((data(omega, 1), tangent))
    h = len(terms[0][1])
    assert h == len([b for b in roots if b[i] == 1])
    assert all(len(u) == h for t, u in terms)
    return terms


P = PolynomialRing(QQ, "N")
N = P.gen()
I = CyclotomicField(4)
ii = I.gen()


def series_field(K, h):
    S = PowerSeriesRing(K, "t", default_prec=h + 8)
    t = S.gen()

    @lru_cache(None)
    def expr(r):
        return (-r * t).exp()

    return S, t, expr


def shift(F, c, j, R):
    """Coefficient of t^j in exp(c*N*t)*F, as a polynomial in N."""
    return R([F[j - i] * c**i / factorial(i) for i in range(j + 1)])


@lru_cache(None)
def jets(k, v=None):
    """Ordinary and corrected moment polynomials in the actual mass exponent."""
    data = fixed_points(k, v)
    h = len(data[0][1])
    S, t, exp_minus = series_field(QQ, h)
    out = [[P(0) for j in range(6)] for z in range(2)]
    for (_, _, u), T in data:
        H = prod(S(t / (1 - exp_minus(r))) for _, _, r in T)
        Q = sum(exp_minus(r) for _, _, r in T)
        for z, U in enumerate((H, H * Q)):
            assert U.prec() > h + 5
            for j in range(6):
                out[z][j] += factorial(j) * shift(U, u, h + j, P)
    assert out[0][0](1) == len(data)
    return out


@lru_cache(None)
def pole(k):
    """At root of unity or rational radial pole. Return the exponential parts."""
    data = fixed_points(k)
    h = len(data[0][1])
    if isinstance(k, tuple):
        m, a = k
        K, y = QQ, -QQ(a) / (m - a)
    else:
        K, y = I, ii
    S, t, exp_minus = series_field(K, h)
    R = PolynomialRing(K, "n")
    ans = [{}, {}]
    for (s, p, u), T in data:
        C = [y ** (-q) * exp_minus(r) for _, q, r in T]
        E = [S(t / (1 - c)) for c in C]
        H = prod(E)
        L = sum(w * (t - z) for z, (w, _, _) in zip(E, T))
        J = sum(w**2 * z * (z - t) for z, (w, _, _) in zip(E, T))
        nums = [sum((-w) ** j * c for c, (w, _, _) in zip(C, T)) for j in range(3)]
        for z, (A, B, D) in enumerate(((S(1), S(0), S(0)), nums)):
            b0 = H * (A * (L**2 + J) + 2 * B * t * L + D * t**2)
            b1 = H * (2 * s * t * (A * L + B * t))
            b2 = H * (s**2 * t**2 * A)
            assert min(b.prec() for b in (b0, b1, b2)) > h + 2
            J0 = sum(
                R.gen() ** j * shift(b, u, h + 2, R) for j, b in enumerate((b0, b1, b2))
            )
            ans[z][p] = ans[z].get(p, 0) + J0
    assert not sum(y**p * u(1) for p, u in ans[0].items())
    return y, ans


def nonzero(f, lower):
    """All integer inputs at least lower via an exact Taylor bound."""
    assert f
    for j in range(lower, lower + 64):
        fac = f(j)
        assert fac
        if all(c * fac >= 0 for c in f(N + j)):
            return j
    raise ArithmeticError("Taylor bound failed")


def jet(k, s, blue, j):
    q = jets(k)
    if s == 1:
        return q[blue][j]
    H = jets((s, 1))
    return q[blue][j] * H[0][0] + (q[0][j] * H[1][0] if blue else P(0))


def split(k, s, blue):
    y, Q = pole(k)
    H = jets((s, 1)) if s > 1 else None
    T = {}
    for p, U in Q[blue].items():
        if H is None:
            T[p] = P(U)
        else:
            T[p] = P(U) * H[0][0] + (P(Q[0][p]) * H[1][0] if blue else P(0))
    assert set(T) == {0, 1}
    return T[0], T[1], y


def test_A(k, s, blue):
    low = 4 if blue else 2
    m2, m3 = [jet(k, s, 0, j)(1) for j in (2, 3)]
    diff = jet(k, s, blue, 3) * m2 - jet(k, s, blue, 2) * m3
    a = nonzero(diff, low)
    f, g, y = split(k, s, blue)
    h = max(nonzero(f + g, low), nonzero(f - g, low))
    assert (f(h) + g(h)) * (f(h) - g(h)) > 0
    assert all(f(n) + y**n * g(n) for n in range(low, h))
    return a, h


def D5(k="spin"):
    x = (5, 4, 3, 2, 1)
    y = (6, 4, 3, 2, 1)

    def forms(v):
        b = sum(q**4 for q in v)
        return b, 3 * (sum(q**2 for q in v) ** 2 - b)

    V = matrix(QQ, [forms(x), forms(y)])
    for z in (0, 1):
        X, Y = jets(k, x)[z], jets(k, y)[z]
        a = X[2] / sum(q**2 for q in x)
        assert Y[2] == a * sum(q**2 for q in y)
        b, e = V.inverse() * vector(P, [X[4], Y[4]])
        alpha = b - 3 * e + 2 * a
        beta = e - a
        if not z:
            assert [q(1) for q in (a, b, e)] == [16, 16, 16]
            assert [q(2) for q in (a, b, e)] == [280, 1120, 640]
        for u in (alpha, beta, alpha + 10 * beta):
            nonzero(u, 4 if z else 2)


def exceptional():
    D5()
    for k in ("min", "spin"):
        for blue in (0, 1):
            base = 2 if not blue else 4
            q = jets(k)[blue]
            p = jets(k)[0]
            if k == "min":
                assert p[4](1) and p[5](1)
                for j in (4, 5):
                    f = q[j] * p[2](1) - p[j](1) * q[2]
                    assert p[j](1) > 0 and f(base) > 0
                    assert nonzero(f, base) == base
            z, T = pole(k)
            for i in range(base, base + 4):
                U = sum(z ** (p * i) * h for p, h in T[blue].items())
                u = P([QQ(c) for c in U])
                assert u(i) < 0 or k == "spin"
                start = nonzero(u(N * 4 + i), 0)
                assert k == "spin" or start == 0


def arithmetic():
    for k in [(3, 1), (4, 1), (5, 1), (5, 2), (7, 2)]:
        m, a = k
        sizes = (1, 2, 3, 4, 5) if m == 3 else (1, 2, 3) if k == (5, 1) else (1,)
        for s in sizes:
            for blue in (0, 1):
                if blue and k == (4, 1):
                    continue
                print(k, s, blue, test_A(k, s, blue))
    for s in (1, 2, 3, 4, 5):
        for z in (0, 1):
            low = 4 if z else 2
            assert nonzero(jet((2, 1), s, z, 2), low) == low
    for m, s in ((2, 3), (2, 5), (3, 5)):
        for blue in (0, 1):

            def square(d, t):
                return jet((d, 1), t, blue, 2) / jet((d, 1), t, 0, 2)(1)

            nonzero(square(m, s) - square(s, m), 4 if blue else 2)
    exceptional()


V0 = frozenset(range(1, 9))
links = ((1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4))
C8 = cartan(links, 8)
G8 = C8.inverse()
adj = {i: frozenset(j for j in V0 if C8[i - 1, j - 1] == -1) for i in V0}


def parts(V):
    V = set(V)
    while V:
        s = V.pop()
        W = {s}
        todo = [s]
        while todo:
            j = todo.pop()
            for t in adj[j] & V:
                V.remove(t)
                W.add(t)
                todo.append(t)
        yield frozenset(W)


def parents(K):
    return frozenset.union(*(adj[j] for j in K)) - K


def point(K, i):
    z = K & adj[i]
    assert len(z) == 1
    return next(iter(z))


def tree(i):
    d = {i: 0}
    Q = [i]
    for j in Q:
        for k in adj[j] - set(d):
            d[k] = 1 + d[j]
            Q.append(k)
    return d


def expand(c):
    # An ascent by one simple root generates the positive roots.
    for i, x in enumerate(C8 * vector(c)):
        if x == -1:
            v = list(c)
            v[i] += 1
            yield tuple(v)


Q8 = set(r for i in V0 for r in orbit(expand, tuple(int(j == i) for j in V0)))
assert len(Q8) == 120


@lru_cache(None)
def sizes(K, b):
    roots = [r for r in Q8 if all(not r[j - 1] for j in V0 - K)]
    U = [sum(r) for r in roots if r[b - 1]]
    assert all(r[b - 1] <= 1 for r in roots)
    P, Q = (prod(QQ(h + m) / h for h in U) for m in (1, 2))
    assert P.denominator() == Q.denominator() == 1
    return ZZ(P), ZZ(Q)


def shape(K, j):
    b = point(K, j)
    d, q = sizes(K, b)
    r = len(K)
    if d == r + 1:
        return str(d)
    if d == 16 and r == 5:
        return "spin"
    if d == 27 and r == 6:
        return "min"
    if d == (r + 1) * r // 2:
        return "ext" + str(r + 1)
    return "other"


def mixed(S):
    count = sum(sum(r[j - 1] for j in S) == 1 for r in Q8)
    pieces = list(parts(V0 - S))
    assert (
        sum(
            prod(sizes(K, point(K, j))[0] for K in pieces if j in parents(K)) for j in S
        )
        == count
    )
    assert count >= 8
    return count > 8


def short(S, i, stats, exceptions):
    I = adj[i] - S
    if not I:
        return
    T = list(parts(V0 - S - I))
    k, ratios = {}, {}
    for s in I:
        U = [K for K in T if s in parents(K)]
        D = [sizes(K, point(K, s)) for K in U]
        k[s] = 4 * prod(QQ(q) / p**2 for p, q in D)
        ratios[s] = []
        for K in U:
            if parents(K) != {s}:
                continue
            stat = shape(K, s)
            assert stat in ("spin", "ext5", "2", "3", "4", "5")
            stats[stat] += 1
            # Casimir quotient independent of log coordinates.
            B = sorted(K)
            ix = B.index(point(K, s))
            M = C8.matrix_from_rows_and_columns(
                [j - 1 for j in B], [j - 1 for j in B]
            ).inverse()
            f = M[ix, ix]
            g = sum(M.row(ix))
            r = k[s] * (f + g) / (f + 2 * g)
            if stat == "spin":
                assert S == {7, 8} and i == 7 and s == 6
                assert r == QQ(35) / 32
            else:
                t = len(K) + 1
                assert r == k[s] * (t + 2) / (2 * (t + 1))
            ratios[s].append((r, stat))
    assert sum(1 / z for z in k.values()) < 1
    for s in I:
        assert len(ratios[s]) == len({a for a, b in ratios[s]})
        for r, stat in ratios[s]:
            if len(I) == 1:
                assert r >= 1
                continue
            assert k[s] > r and 2 * r > k[s]
            H = 1 / r + sum(1 / k[t] for t in I - {s})
            if H <= 1:
                continue

            def contradiction(t):
                expected = r**2 / (k[t] * (2 * r - k[s]))
                bound = max(G8[t - 1, j - 1] / G8[s - 1, j - 1] for j in S)
                return expected, bound

            hits = [
                (t, *contradiction(t))
                for t in I - {s}
                if contradiction(t)[0] > contradiction(t)[1]
            ]
            assert hits
            exceptions.append(
                ("".join(map(str, sorted(S))), i, s, stat, 2 / (H - 1), *hits[0])
            )


def graph():
    cases = 0
    marked = 0
    stats = Counter()
    exceptions = []
    final = Counter()
    frozen = Counter()
    one = []
    for k in range(2, 9):
        for S0 in combinations(sorted(V0), k):
            S = frozenset(S0)
            if not mixed(S):
                continue
            cases += 1
            inactive = list(parts(V0 - S))
            for i in S:
                marked += 1
                if len(S) == 2 and adj[i] <= S:
                    one.append((S0, i))
                short(S, i, stats, exceptions)
                d = tree(i)
                for j in S - {i}:
                    owned = [
                        K for K in inactive if j == min(parents(K), key=lambda s: d[s])
                    ]
                    private = [K for K in owned if len(parents(K)) == 1]
                    sig = tuple(sorted(shape(K, j) for K in private))
                    if not sig:
                        continue
                    shared = tuple(
                        sorted(shape(K, j) for K in owned if K not in private)
                    )
                    blue = adj[i] <= S and j in adj[i]
                    if blue and shared:
                        frozen[sig, shared] += 1
                    terminal = not any(d[q] == d[j] + tree(j)[q] for q in S - {j})
                    if not terminal:
                        assert sig in [("2",), ("3",), ("5",)]
                        continue
                    assert not shared
                    if sig == ("4",):
                        assert not blue
                    if sig in [("ext7",), ("min",), ("3", "5")]:
                        assert len(S) == 2
                    final[sig] += 1
                    for K in private:
                        m = max(
                            0,
                            sum(
                                len(H) for H in inactive if H != K and parents(H) == {j}
                            )
                            - 1,
                        )
                        if m > 0:
                            assert sig == ("3", "5") or (
                                len(K) == 1 and sig in [("2", "3"), ("2", "5")]
                            )
    assert (cases, marked) == (225, 903)
    assert stats == {"2": 115, "3": 40, "4": 5, "5": 6, "ext5": 3, "spin": 1}
    assert len(exceptions) == 12
    assert sorted(one) == [((1, 3), 1), ((2, 4), 2), ((7, 8), 8)]
    assert set(frozen) == {
        ((str(m),), (str(s),))
        for m, s in ((2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (3, 4), (5, 2))
    }
    assert final == {
        ("2",): 326,
        ("3",): 61,
        ("2", "3"): 32,
        ("4",): 18,
        ("ext5",): 12,
        ("2", "5"): 4,
        ("spin",): 4,
        ("ext7",): 1,
        ("3", "5"): 1,
        ("min",): 1,
    }
    print("Short", stats)
    print("Exceptional heights", sorted(exceptions))
    print("Final", final)
    print("Frozen", frozen)
    print("One mass", one)


def invariants():
    # Rank over F_43 gives lower bounds for rational ranks.
    K = GF(43)
    C = system("min")[0].change_ring(K)
    R = PolynomialRing(K, 6, "z")
    Z = R.gens()
    sub = []
    for i in range(6):
        row = list(Z)
        row[i] -= sum(c * x for c, x in zip(C.row(i), Z))
        sub.append(row)
    ranks = []
    for j, upper in ((2, 1), (3, 0), (4, 1), (5, 1)):
        from itertools import combinations_with_replacement

        mon = [prod(u) for u in combinations_with_replacement(Z, j)]
        ids = {tuple(w.exponents()[0]): t for t, w in enumerate(mon)}
        m = len(mon)
        M = matrix(K, 6 * m, m)
        for col, w in enumerate(mon):
            for i, row in enumerate(sub):
                for e, a in (w(*row) - w).dict().items():
                    M[i * m + ids[tuple(e)], col] = a
        ranks.append(M.rank())
        assert ranks[-1] == m - upper
    print("E6 simple reflection ranks", ranks)


def e6_local():
    K = GF(43)
    R = PolynomialRing(K, "u")
    u = R.gen()
    C0, i = system("min")
    C = C0.change_ring(K)

    def reflect(w):
        for j, m in enumerate(w):
            if m:
                yield tuple(vector(w) - m * C0.column(j))

    W = [vector(K, w) for w in orbit(reflect, (0, 0, 0, 0, 0, 1))]
    P = sum(w.column() * w.row() for w in W)
    assert P == 6 * C and C.is_invertible()

    def B(v):
        x = vector(K, v)
        a = C * x
        T = sum((w * x) ** 3 * (w.column() * w.row()) for w in W)
        H = u * C - T
        b = (H - a.column() * a.row()).det() - H.det()
        assert b[5] == -C.det() * (a * x)
        return b

    assert B((36, 39, 0, 40, 31, 3)).degree() == 4
    q = B((41, 18, 34, 15, 18, 13))
    assert q.degree() == 5 and q.is_irreducible()
    z = B((6, 30, 23, 39, 2, 41))
    assert z(35) == 0 and z.derivative()(35) != 0


def curvature():
    for k in ((7, 2), (3, 1), "min"):
        # E6 uses 3 omega_6^vee, independently of the root pole.
        if k == "min":
            C, i = system(k)

            def reflect(w):
                for j, n in enumerate(w):
                    if n:
                        yield tuple(vector(w) - n * C.column(j))

            W = orbit(reflect, (0, 0, 0, 0, 0, 1))
            freq = [ZZ(3 * vector(w) * C.inverse().column(5)) for w in W]
            assert Counter(freq) == {-2: 10, 1: 16, 4: 1}
        else:
            freq = [f[0] for f, _ in fixed_points(k)]
        p, a, b = [sum(n**j * N ** (n - min(freq)) for n in freq) for j in range(3)]
        assert b(0) and b.degree() >= 1 and b.gcd(a * p).is_unit()
    # Clear the mass-displacement equation over a general curvature root.
    S = PolynomialRing(QQ, "a,c,n,v")
    a, c, n, v = S.fraction_field().gens()
    x = (1 - n * v) / (v**2 - n * v)
    b = 2 * a - n + 1 - c
    u = x * (1 - v) / (1 - x)
    D = u - a + c * u / (n * v - 1) + b * x / (1 + x)
    assert D * (v + 1) * (v**2 - 2 * n * v + 1) == -(v - 1) * v * (
        (a - n) * (v + 1 / v) + 2 * a - (n + 1) * c + n**2 + 1
    )


if __name__ == "__main__":
    graph()
    curvature()
    invariants()
    e6_local()
    arithmetic()
    print("All independent angular checks passed.")
