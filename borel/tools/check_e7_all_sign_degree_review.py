"""Independent E7 nonconical sign-degree lower bounds, with exact Q checks.

Run python -B tools/check_e7_all_sign_degree_review.py. See E7_ALL_SIGN_DEGREE_REVIEW.md.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd, factorial, prod
from functools import cache
import sympy as sp
from check_e7_all_path_review import angular
from check_e7_all_minimum_review import A as C

I = tuple(range(7))
S = frozenset(I)
N = tuple(frozenset(j for j in I if C[i, j] < 0) for i in I)
G = tuple(tuple(map(int, r)) for r in (2 * C.inv()).tolist())


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def pieces(V):
    S = set(V)
    while S:
        Q = [S.pop()]
        for i in Q:
            T = S & N[i]
            Q += sorted(T)
            S -= T
        yield frozenset(Q)


def order(T):
    n = len(T)
    if max(len(T & N[i]) for i in T) <= 2:
        return factorial(n + 1)
    return 51840 if T == S - {6} else 2 ** (n - 1) * factorial(n)


@cache
def key(p, q, x, y):
    """Primitive normal, made dominant."""
    D = [0] * 7
    D[p] = y
    D[q] = -x
    while min(D) < 0:
        k = D.index(min(D))
        for i in N[k]:
            D[i] += D[k]
        D[k] = -D[k]
    return tuple(D)


@cache
def orbn(d):
    return 1451520 // prod(order(T) for T in pieces({i for i in I if not d[i]}))


def possible(d):
    A = frozenset(i for i in I if d[i])
    v = [dot(b, d) for b in G]
    for i, j in combinations(I, 2):
        V = S - {i, j}
        if any(not (A & T) for T in pieces(V)):
            continue
        if any(not (N[u] & V) and not d[u] for u in [i, j]):
            continue
        h = gcd(v[i], v[j])
        c = key(i, j, v[i] // h, v[j] // h)
        yield str(i + 1) + str(j + 1), c, (v[i] + v[j]) * orbn(c)


def digits(d):
    return "".join(str(i + 1) * v for i, v in enumerate(d))


def candidates():
    a, b = [tuple(x + y for x, y in zip(G[1], G[i])) for i in (0, 6)]

    def search(T, u=69, D=()):
        if len(D) == 7:
            yield D
        else:
            for x in range(u // T[len(D)] + 1):
                yield from search(T, u - x * T[len(D)], D + (x,))

    for d in search(a):
        if any(d[2:]) and any(d[:6]):
            yield d
    for i, j in product(range(13), range(9)):
        if i * j and i * b[0] + j * b[1] <= 69:
            yield (i, j, 0, 0, 0, 0, 0)


def estimate(d, weight=lambda *_: 1):
    terms = {}
    for pair, c, v in possible(d):
        terms[c] = max(terms.get(c, 0), v * weight(d, pair))
    return sum(terms.values())


t = sp.Symbol("t")


def D(f):
    return sp.expand(t * sp.diff(f, t))


@cache
def partitions(A, d):
    # A5 character in six letters
    R = frozenset(A)
    top = tuple(d[i] if i in R else 0 for i in I)
    g = tuple(sum(top[j] for j in A[i:]) for i in range(6))
    B = Counter()
    for x, w in angular(R, top).items():
        v = tuple(
            h - (x[A[i]] if i < 5 else 0) + (x[A[i - 1]] if i > 0 else 0)
            for i, h in enumerate(g)
        )
        assert min(v) >= 0
        B[v] += w
    return B


@cache
def apoly(A, d, k):
    Q = partitions(A, d)
    Z = [Counter() for _ in range(3)]
    for v, g in Q.items():
        deg = sum(v[:k])
        Z[0][deg] += g
        Z[1][deg] += g * (v[0] - v[1]) ** 2
        Z[2][deg] += g * (v[4] - v[5]) ** 2
    return tuple(sum(c * t**i for i, c in q.items()) for q in Z)


def poly(p):
    return sp.Poly(p, t, domain=sp.QQ)


def shift(d, i):
    return tuple(v + int(j == i) for j, v in enumerate(d))


def acheck(d, pair, k):
    A = (2, 3, 4, 5, 6) if pair == "12" else (0, 2, 3, 4, 5)
    i, j = [int(x) - 1 for x in pair]
    H, h1, h2 = apoly(A, d, k)
    if H == 1:
        return 1
    l, r = [A.index(next(iter(N[y] & set(A)))) + 1 for y in [i, j]]
    T = sum((n + 1) * d[v] for n, v in enumerate(A))
    a, b = dot(G[i], d), dot(G[j], d)
    e1 = apoly(A, shift((0,) * 7, A[l - 1]), k)[0]
    e2 = apoly(A, shift((0,) * 7, A[r - 1]), k)[0]
    X = sp.expand(H * e1 - (0 if d[i] else apoly(A, shift(d, A[l - 1]), k)[0]))
    Y = sp.expand(H * e2 - (0 if d[j] else apoly(A, shift(d, A[r - 1]), k)[0]))
    # Stationary locus in the block direction
    F = poly(6 * D(H) - k * T * H)
    angle = (
        6 * (a * D(X) * Y + b * D(Y) * X) - k * ((a + b) * T + a * l + b * r) * X * Y
    )
    good = F.sqf_part()
    for f in [t, t - 1, F.diff(), H, X, Y, h2, angle] + ([h1] if k >= 2 else []):
        good = good.exquo(good.gcd(poly(f) if not isinstance(f, sp.Poly) else f))
    return [1, 6, 15, 20][k] if good.degree() > 0 else 1


S0 = (1, 1, 1, 1, 1)
S1 = (1, 1, 1, 1, -1)
Ve = (2, 0, 0, 0, 0)
rho = (8, 6, 4, 2, 0)


def vadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scaled(a, b):
    return tuple(x * b for x in a)


def vand(a):
    return prod(x - y for i, x in enumerate(a) for y in a[i + 1 :])


@cache
def axialD(W):
    """D5 even signs, confluence in the five permuted letters."""
    L = vadd(rho, W)
    C = Counter()
    for e in product((1, -1), repeat=5):
        if prod(e) < 0:
            continue
        x = tuple(a * b for a, b in zip(e, L))
        exp = (sum(L) - sum(x)) // 4
        assert 4 * exp == sum(L) - sum(x) and exp >= 0
        v = sp.Rational(vand(x), vand(rho))
        assert v.is_integer
        C[exp] += v
    return poly(sum(v * t**k for k, v in C.items())).exquo(poly((1 - t) ** 10))


def D0(P, h):
    return h * P - 4 * P.diff() * poly(t)


def goodD(d, n=-1):
    # d*S0 active at node 2 for n<0 else node 3, with node 1 label n.
    V = scaled(S0, d)
    k = sum(V)
    W = S1 if n < 0 else S0
    a, b = (4 * d, 3 * d) if n < 0 else (6 * d + 4 * n, 4 * d + 2 * n)
    Q = axialD(V)
    c = 5 * d * (d + 8)  # 4*(lambda,lambda+2 rho)
    X = Q * axialD(W)
    if n <= 0:
        X -= axialD(vadd(V, W))
    Y = Q * axialD(Ve) - axialD(vadd(V, Ve))
    F = D0(Q, k)
    T = 5 * c * Q - D0(F, k)
    U = a * D0(X, k + sum(W)) * Y + b * D0(Y, k + 2) * X
    g = F.sqf_part()
    for f in [F.diff(), Q, X, Y, T, U, poly(t * (1 - t))]:
        g = g.exquo(g.gcd(f))
    return F.degree(), g.degree()


def db(d, pair):
    if pair in ("12", "27"):
        for k in (2, 1, 3):
            v = acheck(d, pair, k)
            if v > 1:
                return v
    return 1


def ray(i, d=1):
    return tuple(d * int(k == i - 1) for k in I)


def check():
    assert vadd(G[0], G[1]) == (8, 11, 14, 20, 15, 10, 5)
    assert vadd(G[6], G[1])[:2] == (6, 10)
    for i, p, t0 in [(1, "27", 1728), (7, "12", 10080), (2, "17", 5292)]:
        assert next(v for pair, c, v in possible(ray(i)) if pair == p) == t0
    D = list(candidates())
    for d in D:
        p = "12" if any(d[2:]) else "27"
        assert next(orbn(c) for pair, c, v in possible(d) if pair == p) == 2016
    R = [d for d in D if estimate(d) <= 140224]
    print("two-plane search", len(D), len(R))
    results = sorted((estimate(d, db), digits(d)) for d in R)
    assert (len(D), len(R)) == (1861, 29)
    assert results[:3] == [(87624, "3"), (134208, "13"), (180792, "113")]
    print("A5 survivors and next", results[:3])
    for n in [0, 1]:
        d = vadd(ray(3), ray(1, n))
        assert goodD(1, n) == (2, 1)
        z = estimate(d, lambda _, pair: 16 if pair == "17" else 1)
        assert z == [152640, 243072][n]
        print(digits(d), "with D5 multiplier", z)
    for d in range(1, 27):
        assert goodD(d) == (2 * d, 2 * d - 1)
    assert 27 * 5292 > 140224 and 2 * 5292 * 16 > 140224
    print("D5 axial checks for d=1..26 passed")
    assert 32 * 1728 * 3 > 140224 and 32 * 10080 * 2 > 140224


def ray_two():
    """Direct E7 character at heights 0 and 1 along node 6."""
    d = ray(1, 2)
    C0 = angular(S, d)

    def unit(i):
        return tuple(2 * int(j == i) for j in range(5))

    def sub(u, v):
        return vadd(u, scaled(v, -1))

    E = [unit(i) for i in range(5)]
    roots = [
        sub(E[0], E[1]),
        sub(E[3], E[4]),
        sub(E[1], E[2]),
        sub(E[2], E[3]),
        vadd(E[3], E[4]),
        scaled(S0, -1),
        (0,) * 5,
    ]
    H = Counter()
    X = Counter()
    opposite = Counter()
    for a, c in C0.items():
        if a[5] > 1:
            continue
        w = scaled(E[0], 2)
        for j in I:
            w = sub(w, scaled(roots[j], a[j]))
        l = a[5] - 2 * a[6]
        if a[5] == 0:
            assert l == 0
            H[w] += c
        else:
            assert l in (-1, 1)
            (X if l == 1 else opposite)[w] += c
    assert X == opposite
    V = E + [scaled(v, -1) for v in E]
    predicted = Counter(vadd(a, b) for i, a in enumerate(V) for b in V[i:])
    predicted[(0,) * 5] -= 1
    assert H == predicted
    spins = list(product((1, -1), repeat=5))
    predicted = Counter(vadd(a, b) for a in V for b in spins if prod(b) < 0)
    predicted.subtract(b for b in spins if prod(b) > 0)
    assert X == predicted
    s = (sp.sqrt(2) + sp.I * sp.sqrt(3)) / sp.sqrt(5)

    @cache
    def exp(k):
        return sp.expand((s if k >= 0 else sp.conjugate(s)) ** abs(k))

    def ev(P, *idx):
        return sp.expand(
            sum(v * prod(w[i] for i in idx) * exp(sum(w[:4])) for w, v in P.items())
            / sp.Integer(2) ** len(idx)
        )

    h, x = ev(H), ev(X)
    assert h == sp.Rational(-18, 5) and x != 0 and all(not ev(H, i) for i in range(5))
    hess = sp.Matrix(5, 5, lambda i, j: ev(H, i, j) / h)
    cov = (hess.inv() * sp.Matrix([ev(X, i) / x for i in range(5)])).applyfunc(
        sp.simplify
    )
    assert len(set(cov[:4])) == 1 and cov[0] and cov[4] and cov[0] ** 2 != cov[4] ** 2
    images = {
        tuple(e * cov[4 if i == j else 0] for i, e in enumerate(E))
        for j in range(5)
        for E in spins
        if prod(E) > 0
    }
    assert len(images) == 80
    assert dot(G[5], d) == 8 and orbn(ray(1)) == 63
    assert next(orbn(c) for p, c, v in possible(d) if p == "27") == 288
    assert 32 * 3456 + 63 * 8 * len(images) == 150912
    print("2 omega1, covector", list(cov), "orbits", len(images), "bound", 150912)


if __name__ == "__main__":
    check()
    ray_two()
