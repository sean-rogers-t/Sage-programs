"""Exact checks for A_WALL_PRODUCTS.md. Run sage -python tools/check_a_wall_products.py."""
from itertools import combinations, product
from random import Random
import sympy as s
from sage.all import PolynomialRing, ZZ
from check_a_strict_parity_four import det


def check_products():
    """Differentiate the product by deleting pairs before taking leading terms."""
    rng = Random(30771)

    def mul(a, b):
        c = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i + j] += x * y
        return c

    count = 0
    types = [0] * 4
    for blocks in [
        [(2, 3)],
        [(2, 2), (1, 2)],
        [(2, 3), (2, 2), (1, 1)],
        [(2, 4), (1, 1)],
        [(3, 3)],
    ]:
        edges = []
        n = 0
        for b, (P, Q) in enumerate(blocks):
            edges.extend(
                (i, j, b) for i in range(n, n + P) for j in range(n + P, n + P + Q)
            )
            n += P + Q
        for test in range(20):
            a = [
                [0, rng.randrange(2), rng.randrange(2), rng.randrange(-3, 4), i + 1]
                for i in range(n)
            ]
            if test % 5 == 0:
                i, j, _ = edges[0]
                a[j] = a[i]
            if test % 5 == 0 and test > 0:
                i, j, _ = edges[1]
                a[j] = a[i]
            l = [[x - y for x, y in zip(a[i], a[j])] for i, j, _ in edges]
            p = [next((i for i, x in enumerate(row) if x), 1000) for row in l]
            assert p.count(1000) <= 2
            R = [s.eye(n)[:, i] - s.eye(n)[:, j] for i, j, _ in edges]
            H = [s.zeros(n) for _ in range(4 * (len(edges) - 2) + 1)]
            for i, j in combinations(range(len(edges)), 2):
                poly = [1]
                for t, row in enumerate(l):
                    if t != i and t != j:
                        poly = mul(poly, row)
                M = R[i] * R[j].T + R[j] * R[i].T
                for h, v in enumerate(poly):
                    if v:
                        H[h] += v * M
            T = sum(sorted(p)[:-2])
            assert next(h for h, v in enumerate(H) if not v.is_zero_matrix) == T
            rank = H[T].rank()
            assert rank >= 2
            for i, x in enumerate(p):
                if x == max(p):
                    assert H[T].row_join(R[i]).rank() == rank
            if p.count(1000):
                types[p.count(1000) - 1] += 1
            else:
                types[2 + int(p.count(max(p)) > 1)] += 1
            count += 1
    print("Product Hessians, one/two exact or finite unique/tied:", count, types)
    loss = 0
    for p in product([1, 2, 3, 4, 1000], repeat=6):
        if p.count(1000) > 2:
            continue

        def B(sub):
            return sum(sorted(x for i, x in enumerate(p) if i not in sub)[:-2])

        J = [{0, 1, 2}, {2, 3, 4}, {3, 4, 5}]
        for r in [2, 3]:
            for S in combinations(J, r):
                assert B(set()) - B(set.union(*S)) <= sum(B(set()) - B(q) for q in S)
                loss += 1
    print("Cut inequalities:", loss)


def v(x):
    return x.valuation() if x else 10**9


def djet(a, E, V):
    powers = [[x**e for x in a] for e in E]

    def D(I):
        return det(
            [
                [t * (e * z) ** k for t, z, k in zip(row, V, I)]
                for e, row in zip(E, powers)
            ]
        )

    n = len(a)
    A = det(powers)
    B = sum(D([int(i == j) for j in range(n)]) for i in range(n))
    C = sum(
        (1 if i == j else 2) * D([int(i == k) + int(j == k) for k in range(n)])
        for i in range(n)
        for j in range(i + 1)
    )
    return A, B, C


def jet(a, E, V):
    N, N1, N2 = djet(a, E, V)
    D, D1, D2 = djet(a, range(len(E)), V)
    assert D
    hess = N2 * D * D - N * D * D2 - 2 * N1 * D * D1 + 2 * N * D1 * D1
    return v(N) - v(D), v(N1 * D - N * D1) - 2 * v(D), v(hess) - 3 * v(D)


def check_gauss():
    """Exact mixed denominator tests in ZZ[t], using direct log jets."""
    t = PolynomialRing(ZZ, "t").gen()
    rng = Random(8071)
    count = ties = hidden = 0
    for P, Q in [(2, 3), (3, 3), (3, 4), (4, 4)]:
        n = P + Q
        for test in range(7):
            C = [0 if test < 4 else rng.randrange(3) for _ in range(n)]
            if test < 4:
                C = [int(i >= P) for i in range(n)]
            a = [
                (1 if i < P else -1) * (1 + C[i] * t + (i % 3) * t**2 + i * t**3)
                for i in range(n)
            ]
            p = sorted(
                [v(a[i] + a[j]) for i in range(P) for j in range(P, n)], reverse=True
            )
            H = p[2]
            T = sum(p[2:])
            w = max(
                sum(min(H, v(x * x - y * y)) for j, y in enumerate(a) if i != j)
                for i, x in enumerate(a)
            )
            V = [rng.randrange(7) for _ in a]
            V[-1] = -sum(V[:-1])
            for k in (1, 2):
                E = [3 - 2 * i for i in reversed(range(k))] + [
                    4 + 2 * i for i in range(k, n)
                ]
                assert sorted(E) == E
                z, grad, hess = jet(a, E, V)
                assert z >= T + 2 * H - k * w
                assert grad >= T + H - k * w
                assert hess >= T - k * w
                count += 1
                ties += hess == T - k * w
                hidden += any(v(a[i] - a[j]) > H for i, j in combinations(range(n), 2))
    print(
        "Adjusted alternants, sharp bounds, deeper same-sign contacts:",
        count,
        ties,
        hidden,
    )


if __name__ == "__main__":
    check_products()
    check_gauss()
