"""Independent E6 sign degree audit. Run with Sage's Python.

We use all two-node deletions, opposition and the full set of A4
Demazure monomials, testing the remaining angular fibers in F_13.
The final D4 test uses a finite algebra and a Krylov rank.
"""

from itertools import product, combinations

I = range(6)
ed = {(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)}
N = [{k for k in I if (j, k) in ed or (k, j) in ed} for j in I]
C = [[2 * int(i == j) - int(j in N[i]) for i in I] for j in I]
dot = lambda v, w: sum(a * b for a, b in zip(v, w))
from math import gcd, factorial
from sympy import Matrix

G = (3 * Matrix(C).inv()).tolist()
G = [list(map(int, r)) for r in G]


def dom(v):
    while min(v) < 0:
        i = v.index(min(v))
        v = tuple(a - v[i] * b for a, b in zip(v, C[i]))
    return v


def comps(S):
    q = set(S)
    while q:
        a = q.pop()
        A = {a}
        for _ in range(6):
            A |= set().union(*(N[i] for i in A)) & q
        q -= A
        yield A


def sz(S):
    """Order of a proper standard parabolic Weyl group in E6."""
    a = 1
    for c in comps(S):
        n = len(c)
        a *= (
            factorial(n + 1)
            if max(len(N[i] & c) for i in c) <= 2
            else (1 << (n - 1)) * factorial(n)
        )
    return a


opp = lambda v: tuple(v[i] for i in (5, 1, 4, 3, 2, 0))


def count(d):
    a = tuple(dot(d, r) for r in G)
    A = {i for i in I if d[i]}
    K = {}
    # For each rational hyperplane orbit keep just the largest contribution.
    for i, j in combinations(I, 2):
        H = set(I) - {i, j}
        if not all(A & c for c in comps(H)):
            continue
        if not all(d[l] or N[l] & H for l in (i, j)):
            continue
        v = tuple((a[j] * (l == i) - a[i] * (l == j)) // gcd(a[i], a[j]) for l in I)
        w = dom(v)
        w = min(w, opp(w))
        n = 51840 // sz({k for k in I if not w[k]}) // (2 if opp(w) == w else 1)
        h = (a[i] + a[j]) // gcd(a[i] + a[j], 3)
        K[w] = max(K.get(w, (0,)), (h * n, h, n, i + 1, j + 1))
    return sum(t[0] for t in K.values()), K


def small():
    a = [5, 9, 10, 15, 11, 7]
    for d in product(*(range(1 + 60 // l) for l in a)):
        if (
            d[0] < d[5]
            or not any(d)
            or d[0] == d[5]
            and not (d[1] or d[2] or d[3] or d[4])
            and d[0] > 1
        ):
            continue
        w = dot(d, a)
        if w <= 60 and w // gcd(w, 3) <= 20:
            yield d


def unresolved():
    for d in small():
        if not (d[0] or d[2] or d[3] or d[4]):
            continue
        if d[0] == 1 and not any(d[1:]):
            continue
        n, K = count(d)
        n *= 1 + (d == opp(d))
        if n <= 8748:
            a = tuple(dot(d, r) for r in G)
            u = (a[1] + a[5]) // gcd(a[1] + a[5], 3)
            assert any(t[1:3] == (u, 432) for t in K.values())
            yield d, n, u


from collections import defaultdict


def schur(tau):
    """Longest Demazure operator of GL5."""
    D = {tau: 1}
    for l in range(4):
        for j in range(l, -1, -1):
            E = defaultdict(int)
            for v, c in D.items():
                m = v[j] - v[j + 1]
                for k in range(min(0, m + 1), max(0, m + 1)):
                    w = list(v)
                    w[j] -= k
                    w[j + 1] += k
                    E[tuple(w)] += c * (1 if m >= 0 else -1)
            D = {w: a for w, a in E.items() if a}
    return D


def apars(d):
    tau = tuple(sum(d[j] for j in (0, 2, 3, 4)[i:]) for i in range(5))
    H = schur(tau)
    a = tuple(dot(d, r) for r in G)
    ell = 3 // gcd(a[1] + a[5], 3)
    b, c = ell * a[1] // 3, ell * a[5] // 3
    m, r = divmod(3 * b + 4 * c + ell * sum(tau), 5)
    assert r == 0

    def layer(j, l):
        V = defaultdict(int)
        for v, q in H.items():
            for S in combinations(range(5), l):
                V[tuple(x + (i in S) for i, x in enumerate(v))] += q
        if d[j] == 0:
            for v, q in schur(tuple(x + (i < l) for i, x in enumerate(tau))).items():
                V[v] -= q
        return {w: a for w, a in V.items() if a}

    return H, layer(1, 3), layer(5, 4), b, c, m, ell


from math import prod


def evaluate(t, p, a):
    H, X, Z, b, c, m, e = a

    def evals(q):
        return {
            v: s * prod(t[i] ** x for i, x in enumerate(v)) % p for v, s in q.items()
        }

    W = evals(H)
    h = sum(W.values()) % p
    u = sum(evals(X).values()) % p
    z = sum(evals(Z).values()) % p
    if h * u * z % p == 0:
        return
    y = [sum(s * v[j] for v, s in W.items()) * pow(h, -1, p) % p for j in range(5)]
    R = [
        [
            (sum(s * v[i] * v[j] for v, s in W.items()) - h * y[i] * y[j]) % p
            for i in range(4)
        ]
        for j in range(4)
    ]
    if Matrix(R).det() % p == 0:
        return
    L = pow(u, b, p) * pow(z, c, p) * pow(h, e - b - c, p) * pow(prod(t), -m, p) % p
    return tuple(sorted(y)), L


points = {
    "000100": [(10,), (3, 6)],
    "001010": [(3,), (8,)],
    "010100": [(2, 10), (3, 7)],
    "101000": [(3, 8), (5, 6), (3, 8, 12), (5, 6, 12)],
    "202000": [(2,), (7,)],
}


def audit():
    print("small list", len(list(small())))
    unseen = set(points)
    rem = []
    for d, n, u in unresolved():
        code = "".join(map(str, d))
        if sum(d[1:]) == 0:
            assert 16 * 432 * u > 8748
            rem.append(d[0])
            continue
        unseen.remove(code)
        a = apars(d)
        p = 13
        vals = [evaluate(t + (1,) * (5 - len(t)), p, a) for t in points[code]]
        assert all(vals) and len({y for y, _ in vals}) == 1
        k = len(vals)
        scale = 1 + (d == opp(d))
        assert len({pow(v, scale, p) for _, v in vals}) == k
        lower = n + scale * (k - 1) * 432 * u
        print(code, n, u, vals[0][0], [x[1] for x in vals], lower)
        assert lower > 8748
    assert not unseen and rem == [2, 3, 4, 6, 9, 12]
    print("end labels", rem)
    # Two distinct signed angular values at each support of size two.
    for x, l in zip((12, 13), (16, 14)):
        p = 17
        assert (12 * x * x + 6 * x + 2) % p == 0 and (24 * x + 6) % p
        h = lambda j: sum((k + 1) * x**k for k in range(j + 1)) % p
        z = ((2 * x + x * x) * h(3) - (1 + 2 * x) * h(4) + h(5)) % p
        assert h(3) ** 11 * x**6 * pow(h(2) * z, -6, p) % p == l
    assert 6 * 36 * 44 > 8748


def d4():
    from sage.all import GF, PolynomialRing, matrix

    k = GF(10007)
    R = PolynomialRing(k, 4, "u")
    x = R.gens()
    v = sum(x)
    h = (sum(u * u for u in x) + v * v) / 2 - 5
    # Spin product via the squared sums and differences.
    K = (
        (v - 1) ** 2 * prod(u + 2 for u in x) - (v + 1) ** 2 * prod(u - 2 for u in x)
    ) / 4
    fs = [
        (u**2 - 4) * (u + v) ** 2 - (g * h) ** 2 for u, g in zip(x, (5, 17, 23, 42))
    ]
    I = R.ideal(fs)
    assert I.dimension() == 0
    M = list(I.normal_basis())
    assert len(M) == 256
    gb = I.groebner_basis()
    # Rank of multiplication by the different detects all nonreduced points.
    diff = matrix(R, [[f.derivative(u) for u in x] for f in fs]).det()

    def mat(f):
        rows = []
        f = f.reduce(gb)
        for m in M:
            row = (f * m).reduce(gb).dict()
            rows.append([row.get(b.exponents()[0], 0) for b in M])
        return matrix(k, rows)

    assert mat(diff).rank() == 256
    U, V = mat(K), mat(h)
    assert V.rank() == U.rank() == 256
    D = U**2 * V ** (-3)
    u = matrix(k, 1, 256, [int(m == R.one()) for m in M])
    rows = []
    for _ in range(129):
        rows.append(u.row(0))
        u = u * D
    assert matrix(k, rows).rank() == 128
    print("D4 over F_10007: 256 reduced points, Krylov rank 128")


if __name__ == "__main__":
    audit()
    d4()
