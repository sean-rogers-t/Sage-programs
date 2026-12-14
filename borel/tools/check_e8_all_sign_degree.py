"""E8 two-cost normals for sign degrees. Python and SymPy."""
from functools import lru_cache

from math import factorial, prod

from sympy import Matrix

I = tuple(range(1, 9))
E = ((1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4))
N = {i: {j for j in I if (i, j) in E or (j, i) in E} for i in I}
C = Matrix([[2 * (i == j) - (j in N[i]) for j in I] for i in I])
B = C.inv()
assert B == B.applyfunc(int) and C.det() == 1
G = {i: tuple(map(int, B.row(i - 1))) for i in I}


def comps(T):
    T = set(T)
    while T:
        A = {T.pop()}
        for _ in I:
            A |= set.union(*(N[i] for i in A)) & T
        T -= A
        yield tuple(sorted(A))


def order(T):
    n = len(T)
    if max(len(N[i].intersection(T)) for i in T) < 3:
        return factorial(n + 1)
    if set(T) == set(I) - {7, 8}:
        return 51840
    if set(T) == set(I) - {8}:
        return 2903040
    return 2 ** (n - 1) * factorial(n)


D = {i: tuple(comps(set(I) - {i})) for i in I}
O = {i: 696729600 // prod(order(T) for T in D[i]) for i in I}
assert list(O.values()) == [2160, 17280, 69120, 483840, 241920, 60480, 6720, 240]


from fractions import Fraction as Fr


def normal(i, j, d):
    a, b = (sum(x * y for x, y in zip(G[z], d)) for z in (i, j))
    x = Fr(a, b)
    base, order0 = getline(i, j, x.numerator, x.denominator)
    return base, order0, 2 * (a + b) * order0


@lru_cache(None)
def getline(i, j, a, b):
    v = [int(i == t) * b - int(j == t) * a for t in I]
    while min(v) < 0:
        k = v.index(min(v))
        v = [
            m - v[k] * ((2 if k == l else 0) - (l + 1 in N[k + 1]))
            for l, m in enumerate(v)
        ]
    base = tuple(Fr(m, sum(v)) for m in v)
    L = tuple(t for t, m in zip(I, v) if m == 0)
    order0 = 696729600 // prod(order(T) for T in comps(L)) // 2
    return base, order0


def good(i, j, d):
    return all(any(d[x - 1] for x in T) for T in comps(set(I) - {i, j})) and all(
        d[x - 1] or N[x] - {i, j} for x in (i, j)
    )


def orb(d):
    out = {}
    for i, j in [(1, 2), (2, 8), (1, 8), (2, 5), (2, 3), (3, 8), (1, 5), (2, 7)]:
        if not good(i, j, d):
            continue
        v, t, b = normal(i, j, d)
        if v not in out or b > out[v][0]:
            out[v] = (b, i, j)
    return sum(x[0] for x in out.values()), max(out.values(), default=(0,)), len(out)


def w(S):
    return tuple(int(str(i) in S) for i in I)


def gen(vals, S):
    if not vals:
        yield ()
        return
    for a in range(S // vals[0] + 1):
        for v in gen(vals[1:], S - vals[0] * a):
            yield (a,) + v


THRESHOLD = 2626560


def scan():
    out = []
    for d0, d1, d2, d3, d4, d5, d6 in gen((6, 8, 11, 16, 13, 10, 7), 86):
        t = (d0, d1, d2, d3, d4, d5, d6)
        v = sum(k * j for k, j in zip(t, (6, 8, 11, 16, 13, 10, 7)))
        if v > 86 or not any(t[1:]):
            continue
        for d7 in range((86 - v) // 4 + 1):
            d = t + (d7,)
            H = sum(m * j for m, j in zip(d, (7, 11, 14, 21, 17, 13, 9, 5)))
            if H >= 20 and good(2, 8, d) and normal(2, 8, d)[2] > THRESHOLD:
                continue
            if orb(d)[0] <= THRESHOLD:
                out.append("".join(str(i + 1) * v for i, v in enumerate(d)))
    expected = (
        ["7" * m for m in range(1, 7)] + ["78", "6"] + ["2" * m for m in range(1, 11)]
    )
    assert sorted(out) == sorted(expected)
    print("Residual inner cases", sorted(out))
    assert len(list(gen((6, 8, 11, 16, 13, 10, 7, 4), 86))) == 39739
    for h, p, q in [
        ("1", (2, 8), 967680),
        ("8", (1, 2), 86400),
        ("2", (1, 8), 241920),
        ("6", (2, 8), 1797120),
        ("7", (1, 2), 172800),
        ("78", (1, 2), 259200),
    ]:
        assert good(*p, w(h)) and normal(*p, w(h))[2] == q
    assert 2 * 15120 * 87 > THRESHOLD
    assert 31 * 86400 > THRESHOLD and 3 * 967680 > THRESHOLD
    assert min(21 * 2 * 86400, 21 * 172800, 32 * 241920) > THRESHOLD
    assert all(a + b == c for a, b, c in zip(G[1], G[8], (6, 8, 11, 16, 13, 10, 7, 4)))
    assert all(1 < a / b < 2 for a, b in list(zip(G[1], G[8]))[1:7])
    print("All strengthened lower bounds exceed", THRESHOLD)


if __name__ == "__main__":
    scan()
