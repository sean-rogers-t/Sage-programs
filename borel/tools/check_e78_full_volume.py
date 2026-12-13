"""Exact checks for E78_FULL_VOLUME.md. Run with sage -python.

The default computes every necessary ideal and independently rebuilds
exceptional quotient tests by Freudenthal and direct differentiation.
--slow repeats the D checks with unsimplified gradients and a Vandermonde.
"""
import argparse
from sage.all import (
    QQ,
    PolynomialRing,
    QuadraticField,
    Partitions,
    binomial,
    matrix,
    vector,
    CartanMatrix,
)
from functools import lru_cache
from math import prod, factorial


def casimir(n):
    """First quotient calculation by tensor products and radial Casimir."""
    from check_stretched_exceptional import fundamental_gram

    G, _, _, character = fundamental_gram(n, True, selected=[])
    R = G[0][0].parent()
    H = matrix(R, [G[i] for i in range(n)])

    def check(x, target=None):
        q = character(x)
        equations = [q] + list(H * vector(R, [q.derivative(t) for t in R.gens()]))
        if target is None:
            assert list(R.ideal(equations).groebner_basis()) == [1]
        else:
            assert all(f(*target) == 0 for f in equations)

    quotient_cases(n, check)
    print("Casimir checks passed, E" + str(n), flush=True)


def quotient_cases(n, check):
    if n == 6:
        check((1, 0, 0, 0, 0, 0), (0, -3, 0, 9, 0, 0))
        check((0, 2, 0, 0, 0, 0), (0,) * 6)
        check((3, 0, 0, 0, 0, 0))
    else:
        check((3, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, -1, 0))
        check((0, 0, 0, 0, 0, 0, 2), (0, 2, 2, 3, -3, 0, 1))


def root_audit(n):
    """Independent quotient proof by Laurent convolution on weight orbits."""
    A = CartanMatrix("E" + str(n))
    M = A.inverse()
    s = int(A.det())
    B = [[int(s * x) for x in row] for row in M]
    A = [tuple(map(int, row)) for row in A]

    def sub(x, y):
        return tuple(a - b for a, b in zip(x, y))

    def add(x, y):
        return tuple(a + b for a, b in zip(x, y))

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))

    def cov(x):
        return tuple(dot(x, row) for row in B)

    def norm(x):
        return dot(x, cov(x))

    def refl(x, i):
        return tuple(a - x[i] * b for a, b in zip(x, A[i]))

    def dominant(x):
        while min(x) < 0:
            x = refl(x, x.index(min(x)))
        return x

    def orbit(x):
        todo = [x]
        out = {x}
        while todo:
            v = todo.pop()
            for i in range(n):
                if v[i]:
                    u = refl(v, i)
                    if u not in out:
                        out.add(u)
                        todo.append(u)
        return out

    roots = [v for v in orbit(A[0]) if min(cov(v)) >= 0]

    def desc(x, y):
        if x == y:
            return True
        d = cov(sub(x, y))
        return min(d) >= 0 and all(z % s == 0 for z in d)

    # All lower dominant candidates by root-lattice order, parents first.
    @lru_cache(None)
    def below(x):
        h = cov(x)

        def rec(j, t):
            if j == n:
                if all(z % s == 0 for z in t):
                    yield ()
                return
            for i in range(1 + min(a // b for a, b in zip(t, B[j]))):
                for v in rec(j + 1, t):
                    yield (i,) + v
                t = sub(t, B[j])

        return sorted(rec(0, h), key=lambda v: -sum(cov(v)))

    # Freudenthal at dominant representatives, extending by Weyl symmetry.
    @lru_cache(None)
    def weights(x):
        d = dict.fromkeys(orbit(x), 1)
        rho = (1,) * n
        bound = norm(x)
        for y in below(x)[1:]:
            r = 0
            for a in roots:
                t = cov(a)
                z = add(y, a)
                while norm(z) <= bound:
                    r += 2 * dot(z, t) * d.get(z, 0)
                    z = add(z, a)
            b = norm(add(x, rho)) - norm(add(y, rho))
            assert r > 0 and r % b == 0, (x, y, r, b)
            d.update(dict.fromkeys(orbit(y), r // b))
        return d

    unit = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    dim = (
        [27, 78, 351, 2925, 351, 27]
        if n == 6
        else [133, 912, 8645, 365750, 27664, 1539, 56]
    )
    assert [sum(weights(x).values()) for x in unit] == dim

    # Coefficient of weight y in the product of fundamental characters X^x.
    @lru_cache(None)
    def coeff(x, y):
        if not desc(x, y):
            return 0
        if x == y:
            return 1
        if sum(x) == 1:
            return weights(x).get(y, 0)
        i = min((j for j in range(n) if x[j]), key=dim.__getitem__)
        t = sub(x, unit[i])
        if sum(t) == 1:
            return sum(
                m * weights(t).get(sub(y, v), 0) for v, m in weights(unit[i]).items()
            )
        return sum(
            m * coeff(t, dominant(sub(y, v))) for v, m in weights(unit[i]).items()
        )

    R = PolynomialRing(QQ, n, "x")

    def expand(top, d):
        e = {}
        for y in below(top):
            e[y] = d(y) - sum(m * coeff(v, y) for v, m in e.items() if m)
        return sum(
            m * prod(u**i for u, i in zip(R.gens(), v)) for v, m in e.items() if m
        )

    def check(x, target=None):
        print("direct", n, x, flush=True)
        w = weights(x)
        q = expand(x, lambda y: w.get(y, 0))
        print(q, flush=True)
        equations = [q]
        for z in unit:
            b = weights(z)
            a = [(v, m, cov(v)) for v, m in (w if len(w) < len(b) else b).items()]
            other = b if len(w) < len(b) else w

            # Weight-y coefficient of s times (D chi_x, D chi_z).
            def d(y):
                acc = 0
                for v, m, p in a:
                    t = sub(y, v)
                    k = other.get(t, 0)
                    if k:
                        acc += k * m * dot(t, p)
                return acc

            equations.append(expand(add(x, z), d))
        if target is None:
            assert list(R.ideal(equations).groebner_basis()) == [1]
        else:
            assert all(f(*target) == 0 for f in equations)
        print("passed", flush=True)

    quotient_cases(n, check)


def trace(a, k):
    H = [1, 0, -1] + [0] * k
    for x in a:
        for j in range(1, k + 1):
            H[j] += x * H[j - 1] - (H[j - 2] if j >= 2 else 0)
    return H[k]


def profiles(n, k, slow):
    count = 0
    for r in range(k):
        R = PolynomialRing(QQ, r + 1, "x")
        for free in range(n + 1):
            for u in Partitions(free, length=r):
                for p in range((n - free) // 2 + 1):
                    fixed = [R(2)] * p + [R(-2)] * (n - free - p)
                    a = fixed + sum(([x] * int(m) for x, m in zip(R.gens(), u)), [])
                    q = trace(a, k)
                    D = prod(
                        x - y for i, x in enumerate(R.gens()[:r]) for y in R.gens()[:i]
                    )
                    if slow:
                        assert list(
                            R.ideal(
                                [q, 1 - R.gens()[-1] * D]
                                + [q.derivative(x) for x in R.gens()[:r]]
                            ).groebner_basis()
                        ) == [1]
                    # Append each distinct free letter once.
                    b = a + list(R.gens()[:r])
                    H = [
                        R(
                            (-1) ** i
                            * (
                                binomial(n + k - i - 1, i)
                                + binomial(n + k - i - 2, i - 1)
                            )
                        )
                        if j % 2 == 0
                        else R(0)
                        for j in range(k + 1)
                        for i in [j // 2]
                    ]
                    for x in b:
                        for j in range(1, k + 1):
                            H[j] += x * H[j - 1]
                    assert list(R.ideal(H[k - r :]).groebner_basis()) == [1]
                    count += 1
    print(n, k, count, "unit profiles", flush=True)


def witnesses():
    a = QuadraticField(3).gen()
    b = (QuadraticField(5).gen() + 1) / 2
    for k, w in [
        (4, [a, a, -a, -a, 0, 0]),
        (2, [2, 2, -2, -2, 0, 0, 0]),
        (4, [-2, b, b, b] + [1 - b] * 3),
    ]:
        K = a.parent() if len(w) == 6 else b.parent()
        R = PolynomialRing(K, "z")
        assert not trace(w, k)
        for j, x in enumerate(w):
            if x in (2, -2):
                continue
            assert not trace(w[:j] + [x + R.gen()] + w[j + 1 :], k).derivative()(0)
    print("Pinned witnesses passed.", flush=True)


def degrees():
    M = CartanMatrix("E8").inverse()
    order = 696729600
    assert order // (2**6 * factorial(7)) == 2160
    assert order // factorial(8) == 17280
    v = 2160 * M[7, 0] * 64 + 17280 * M[7, 1]
    assert v == 328320
    assert [v * k**8 for k in (3, 5)] == [2154107520, 128250000000]
    assert [2 * 21312 * 3**7, 9792 * 2**7] == [93218688, 1253376]
    print("Degrees passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument(
        "--slow", action="store_true", help="also saturate the original D gradients"
    )
    args = p.parse_args()
    for n in (6, 7):
        casimir(n)
        root_audit(n)
    witnesses()
    for n, k in ((6, 2), (7, 3), (7, 5)):
        profiles(n, k, args.slow)
    degrees()
