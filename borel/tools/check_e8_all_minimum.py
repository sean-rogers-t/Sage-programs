"""Minimum degree among all nontrivial E8 irreducibles. Run with Python and SymPy."""
from functools import lru_cache
from itertools import product, combinations
from math import factorial, prod

from sympy import Matrix, zeros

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


def bound(T, d):
    a = [i for i in T if d[i]]
    k = len(T)
    if not a or max(len(N[i].intersection(T)) for i in T) > 2:
        return 1
    if len(a) == 1:
        i = a[0]
        if len(N[i].intersection(T)) < 2:
            return 1 + (2**k - 1) * (d[i] - 1)
        if k == 3 and d[i] == 1:
            return 4
    if k == 2 and len(a) == 2 and all(d[i] == 1 for i in T):
        return 3
    return 1


@lru_cache(None)
def subs(T):
    return [
        R
        for k in range(1, len(T) + 1)
        for R in combinations(T, k)
        if len(list(comps(R))) == 1
    ]


@lru_cache(None)
def angular(T, a):
    d = dict(zip(T, a))
    return max(bound(R, d) for R in subs(T))


def heights(d):
    return {i: sum(x * y for x, y in zip(G[i], d)) * O[i] for i in I}


def test(cap):
    R = []

    # Lower bound obtained by retaining just the three end contributions,
    # separately for each active node different from the omitted one.
    def rec(v, acc):
        if len(v) < 8:
            i = len(v)
            for m in range(3):
                delta = m * sum(O[j] * G[j][i] for j in (1, 2, 8) if i != j - 1)
                if acc + delta > cap:
                    break
                rec(v + (m,), acc + delta)
            return
        if not any(v):
            return
        h = heights(v)
        r = 0
        for i, Z in D.items():
            d = [tuple(v[j - 1] for j in T) for T in Z]
            if all(map(any, d)):
                r += h[i] * prod(angular(T, u) for T, u in zip(Z, d))
        if r <= cap:
            R.append((r, "".join(map(str, v))))

    rec((), 0)
    return sorted(R)


assert test(328320) == [(11520, "01000000"), (56160, "00000001"), (86880, "10000000")]
print("Only the three end fundamental weights remain.")


def order_four():
    A = C[:7, :7]
    s = [Matrix.eye(7) - Matrix.eye(7)[:, i] * A.row(i) for i in range(7)]
    roots = {tuple(Matrix.eye(7)[:, 0])}
    q = list(roots)
    for x in q:
        for m in s:
            v = tuple(m * Matrix(x))
            if v not in roots:
                roots.add(v)
                q.append(v)
    assert len(roots) == 126
    top = max(roots, key=sum)
    assert tuple(A * Matrix(top)) == (1, 0, 0, 0, 0, 0, 0)

    # Root-torus characters alpha^x -> i^(x4), split into real and imaginary parts.
    def moments(h):
        value = 7 * h[0] + sum(h[x[3] % 4] for x in roots)
        gradient = sum((h[x[3] % 4] * Matrix(x) for x in roots), zeros(7, 1))
        hessian = sum((h[x[3] % 4] * Matrix(x) * Matrix(x).T for x in roots), zeros(7))
        assert gradient == zeros(7, 1)
        return value, hessian

    assert moments([0, 1, 0, -1]) == (0, zeros(7))
    val, M = moments([1, 0, -1, 0])
    assert val == -3 and (M * A).eigenvals() == {-4: 6, 4: 1}
    q = [(0, 0, 0, 1, 0, 0, 0)]
    seen = set(q)
    for x in q:
        for m in s:
            z = tuple(t % 4 for t in m.T * Matrix(x))
            if z not in seen:
                seen.add(z)
                q.append(z)
    print("E7 order-four orbit", len(q), "Hessian", (M * A).eigenvals())
    assert len(q) == 1260
    assert O[8] * G[8][0] * len(q) > 328320
    assert O[1] * G[1][1] * 49 > 328320


order_four()
