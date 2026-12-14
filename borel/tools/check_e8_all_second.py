"""E8 second smallest irreducible Springer degree. Run under sage -python."""
from sage.all import CartanMatrix, matrix, vector
from check_stretched_exceptional import fundamental_gram
from sage.all import PolynomialRing, QQ, ZZ
from math import comb, prod
from itertools import combinations
from functools import lru_cache

P = PolynomialRing(QQ, "x")
x = P.gen()


def data(L):
    """Alternant limit and its second derivative along a difference."""
    n = len(L)
    dim = prod(a - b for a, b in combinations(L, 2)) // prod(
        a - b for a, b in combinations(range(n, 0, -1), 2)
    )
    C = n * sum(a * a for a in L) - sum(L) ** 2 - n * n * (n * n - 1) // 12
    m = ZZ(2 * C * dim) / (n * (n * n - 1)) if n > 1 else ZZ(0)
    return dim, m


@lru_cache(None)
def axis(d, r):
    n = len(d) + 1
    s = n - r
    e = [sum(d[i:]) + n - 1 - i for i in range(n)]
    e0 = r * (r - 1) // 2
    N, U, V = P.zero(), P.zero(), P.zero()
    for I in combinations(range(n), r):
        L = [e[i] for i in I]
        M = [e[i] for i in range(n) if i not in I]
        a, b = data(L)
        c, p = data(M)
        z = (-1) ** (sum(I) - e0) * x ** (sum(L) - e0)
        N += z * (a * c)
        U += z * (b * c)
        V += z * (a * p)
    f, w = N.quo_rem((x - 1) ** (r * s))
    assert w == 0
    R = n * x * f.derivative() - r * sum(i * a for i, a in enumerate(d, 1)) * f
    assert R and R(1) == 0
    kill = x * (x - 1) * R.derivative() * f
    if r > 1:
        kill *= U * (x - 1) ** 2 + 2 * s * x * N
    if s > 1:
        kill *= V * (x - 1) ** 2 + 2 * r * x * N
    # Delete all roots not certified simple.
    J = R // R.gcd(R.derivative())
    z = J.degree() - J.gcd(kill).degree()
    q = z * comb(n, r)
    if r == s:
        assert q % 2 == 0
        q //= 2
    return q


@lru_cache(None)
def bound(d):
    if not any(d):
        return 1
    k = len(d)
    if not any(d[1:]):
        return d[0] ** k
    if not any(d[:-1]):
        return d[-1] ** k
    if d[::-1] < d:
        return bound(d[::-1])
    b = max(bound(d[:-1]), bound(d[1:]))
    if b >= 100:
        return b
    q = 1
    for r in range(1, (k + 1) // 2 + 1):
        q += axis(d, r)
        if q >= 100:
            break
    return max(b, q)


W = (5, 10, 15, 12, 9, 6, 3)


def cases(H=0, d=(), b=1):
    if len(d) == 7:
        if H:
            yield H, d, b
        return
    for p in range(16):
        a = H + p * W[len(d)]
        if a * max(b, p) > 719:
            break
        u = d + (p,)
        j = bound(u)
        if a * j <= 719:
            yield from cases(a, u, j)


def chains():
    assert 3 * 16**2 >= 720
    choices = sorted(cases())
    assert choices == [
        (3, (0,) * 6 + (1,), 1),
        (5, (1,) + (0,) * 6, 1),
        (60, (1,) * 7, 1),
    ]
    print("Remaining A7 letters", choices)
    assert 720 * 17280 == 12441600
    B = CartanMatrix("E8").inverse()
    assert tuple(B[1, j] for j in (0, 2, 3, 4, 5, 6, 7)) == W
    assert B[0, 1] == 5 and B[7, 1] == 3 and B[7, 0] == 2
    # Cases with an omitted label on node two.
    other = [
        2160 * 15 * 3**6,
        69120 * (B[2, 0] + 2 * B[2, 1]) * 2**6,
        241920 * (B[4, 7] + 2 * B[4, 1]) * 2**4,
        241920 * (sum(B[4]) - B[4, 1]),
        240 * 3 * 3 * 10080,
    ]
    assert min(other) > 12441600
    print("Remaining strict inequalities", other)


def ridge():
    G, _, _, _ = fundamental_gram(7, True, selected=[])
    R = G[0][0].parent()
    assert list(R.ideal([R.gen(0)] + list(G[0])).groebner_basis()) == [1]
    print("E7 adjoint has smooth torus zeros")
    C = CartanMatrix("E8")
    h = vector(ZZ, [0] * 7 + [1])
    k = h - C.column(7)
    assert k + h == vector(ZZ, [0] * 6 + [1, 0])
    assert matrix(ZZ, [h, k])[:, 6:].det() == -1
    a = C.inverse().column(0)
    assert h * a == k * a == 2 and a[1] == 5
    assert matrix(QQ, [[1, 2], [2, 1]]).det() == -3
    V = 240 * 2 * 21312 + 17280 * 5
    R = 240 * 56 // 2
    assert V == 10316160 and R == 6720 and V - R * 80 == 9778560
    print("Volume", V, "ridges", R, "correction", R * 80, "degree", V - R * 80)


if __name__ == "__main__":
    chains()
    ridge()
