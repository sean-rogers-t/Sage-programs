"""Lower bounds for E7 actual degrees using only retained angular systems."""
from collections import Counter
from functools import lru_cache
from itertools import product, combinations
from math import comb, factorial, prod

from sympy import Matrix, Symbol, diag, diff, factor, gcd, ones, zeros

I = tuple(range(1, 8))
E = ((1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (2, 4))
N = {i: {j for j in I if (i, j) in E or (j, i) in E} for i in I}
C = Matrix([[2 * (i == j) - (j in N[i]) for j in I] for i in I])
B = 2 * C.inv()
assert B == B.applyfunc(int) and C.det() == 2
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
    if set(T) == set(I) - {7}:
        return 51840
    return 2 ** (n - 1) * factorial(n)


D = {i: tuple(comps(set(I) - {i})) for i in I}
O = {i: 2903040 // prod(order(T) for T in D[i]) for i in I}
assert list(O.values()) == [126, 576, 2016, 10080, 4032, 756, 56]


def bound(T, d):
    """A bound valid for all lifts of labels capped at 4."""
    a = [i for i in T if d[i]]
    k = len(T)
    if not a or max(len(N[i].intersection(T)) for i in T) > 2:
        return 1
    if len(a) == 1:
        i = a[0]
        if len(N[i].intersection(T)) < 2:
            return 1 + (2**k - 1) * (d[i] - 1)
        if k == 4 and d[i] == 1:
            return 11
    if len(a) == 2 and a[0] in N[a[1]]:
        if k in (2, 3) and d[a[0]] == d[a[1]] == 1:
            return 2 * k - 1
        if k == 6:
            for i, j in (a, a[::-1]):
                if len(N[i].intersection(T)) == 1 and d[j] == 1 and d[i] < 4:
                    return 7 * d[i] + 1
    return 1


@lru_cache(None)
def subs(T):
    return [R for k in range(1, len(T) + 1) for R in combinations(T, k)
            if len(list(comps(R))) == 1]


@lru_cache(None)
def angular(T, a):
    d = dict(zip(T, a))
    return max(bound(R, d) for R in subs(T))


def heights(d):
    return {i: sum(x * y for x, y in zip(G[i], d)) * O[i] for i in I}


def test():
    # End facets already eliminate most boxes without angular information.
    records, tested = {}, 0
    for d in product(range(5), repeat=7):
        if not any(d):
            continue
        m = sum(d)
        h = heights(d)
        if sum(h[i] for i in (1, 2, 7) if m > d[i - 1]) > 33664:
            continue
        tested += 1
        total = 0
        for i, facets in D.items():
            a = [tuple(d[j - 1] for j in T) for T in facets]
            if all(map(any, a)):
                total += h[i] * prod(angular(T, v) for T, v in zip(facets, a))
        if total <= 33664:
            records[d] = total
    fundamental = lambda j: tuple(int(i == j) for i in I)
    assert tested == 3048
    assert records == {fundamental(j): v for j, v in ((1, 2416), (2, 672), (7, 1980))}
    assert heights(fundamental(2))[1] == 504 and heights(fundamental(2))[7] == 168
    print(5**7 - 1, "boxes.", tested, "end survivors.", records)


def chains():
    # A4. Projective normalized e2, transverse Hessian at 1,1,1,-2,-2.
    x = Matrix([1, 1, 1, -2, -2])
    m = len(x)
    g = Matrix([t * (sum(x) - t) for t in x])
    assert g == -2 * ones(m, 1) and sum(g) != 0
    H = diag(*g) + x * x.T - diag(*(t**2 for t in x))
    A = Matrix.eye(m)[:, :-1] - Matrix([0] * (m - 1) + [1]) * ones(1, m - 1)
    assert (A.T * H * A).det() != 0
    # A6. F = h_(p+1) h_1 - h_(p+2). Hessian along an equal-letter difference.
    s = Symbol("s")

    def row(k):
        f = sum(comb(5 + k - i, 5) * s**i for i in range(k + 1))
        g = 2 * sum(comb(6 + k - i, 7) * s**i for i in range(k + 1))
        return f, g

    for p in (1, 2, 3):
        a, b = row(p + 1)
        c, e = row(p + 2)
        f = a * (s + 6) - c
        transverse = b * (s + 6) + 2 * a - e
        r = (7 * s * diff(f, s) - (p + 2) * f).expand()
        assert r.as_poly(s).degree() == p + 1 and r.subs(s, 1) == 0
        assert not gcd(r, diff(r, s) * s * f * transverse).has(s)
        print("A6", p, factor(r))


def exceptional():
    # E6 order-three adjoint stationary points. Use roots in simple coordinates.
    e = 6
    A = C[:e, :e]
    reflections = [Matrix.eye(e) - Matrix.eye(e)[:, i] * A.row(i) for i in range(e)]

    def orbit(mats, v, mod=0):
        seen = {tuple(v)}
        queue = [v]
        while queue:
            x = queue.pop()
            for g in mats:
                w = g * x
                if mod:
                    w = w.applyfunc(lambda a: a % mod)
                if tuple(w) not in seen:
                    seen.add(tuple(w))
                    queue.append(w)
        return seen

    R = orbit(reflections, Matrix.eye(e)[:, 0])
    v = Matrix.eye(e)[:, 3]
    assert len(R) == 72 and len(orbit([g.T for g in reflections], v, 3)) == 80
    sets = [[Matrix(r) for r in R if r[3] % 3 == j] for j in range(3)]
    assert list(map(len, sets)) == [18, 27, 27] and 6 + len(sets[0]) - len(sets[1]) == -3
    assert all(sum(U, zeros(e, 1)) == zeros(e, 1) for U in sets)
    H = [sum((r * r.T for r in U), zeros(e, e)) for U in sets]
    assert H[1] == H[2] and (H[0] - H[1]) * A == -3 * Matrix.eye(e)

    # D6 spin. u_i^2 = -v, v=prod u_i, v^4=1. Use exponents of an eighth root.
    cnt = Counter()
    for v in (0, 2, 6):
        choices = [j for j in range(8) if (2 * j - 4 - v) % 8 == 0]
        assert len(choices) == 2 and not set(choices).intersection({0, 4})
        for t in product(choices, repeat=6):
            if sum(t) % 8 == v:
                cnt[min(t, tuple(-j % 8 for j in t))] += 1
    assert len(cnt) == 48 and set(cnt.values()) == {2}
    assert (2 * Matrix.eye(6) - ones(6, 6)).det() != 0
    print("omega_2 N >=", 504 * (1 + len(cnt)) + 168 * 80)


if __name__ == "__main__":
    chains()
    exceptional()
    test()
