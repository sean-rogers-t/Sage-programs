"""Independent primitive pair checks with SageMath, using ordinary Python.

A2/A3 normalized Schur functions via complete functions, Jacobi-Trudi,
and the positive Pieri rule. Compare modular divisor possibilities with
the main checker at its own primes. No ambient-character calculation.
"""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import product
from math import prod
from sage.all import GF, ZZ, PolynomialRing, matrix, identity_matrix, vector
import check_wall_larger as main
from check_wall_local import TESTS, allowed


def inputs():
    # Generate all width-feasible pairs using the unpruned parity
    # envelope. Enumerate simple supports by connected arms.
    out = {2: set(), 3: set()}
    main_rows = {(r, tuple(I)): (k, v) for r, I, k, v in main.configs()}
    total = 0
    for r in [6, 7, 8]:
        A = 2 * identity_matrix(ZZ, r)
        for i, j in [(0, 2), (1, 3)] + [(i, i + 1) for i in range(2, r - 1)]:
            A[i, j] = A[j, i] = -1
        inv = A.inverse()
        for x, y, z in product(range(2), range(3), range(r - 3)):
            lengths = (x, y, z)
            if sum(lengths) < 4 or sum(lengths) >= r - 1 or lengths.count(0) > 1:
                continue
            k = {3: 1}
            for h, arm in zip(lengths, [[1], [2, 0], list(range(4, r))]):
                for j in arm[:h]:
                    k[j] = 1
                k[arm[h - 1] if h else 3] += len(arm) - h
            total += 1
            rows = []
            for j in [0, 1, r - 1]:
                opp = 5 - j if r == 6 and j != 1 else j
                rows.append({i: int(6 * (inv[j, i] + inv[opp, i])) for i in k})
            # Compare the separately constructed support, multiplicities
            # and widths directly to the input data of the prefix search.
            I = sorted(k)
            v = {i: sum(k[j] for j in k if A[i, j] == -1) for i in k}
            assert main_rows.pop((r, tuple(I))) == (k, v)
            assert [[row[i] for i in I] for row in rows] == [
                [2 * x for x in row] for row in main.costs(r, I)
            ]
            for par in product([1, 2], repeat=len(k)):
                start = dict(zip(k, par))
                extra = {
                    i: (r - k[i] if start[i] == 1 else k[i])
                    - 2
                    - start[i]
                    + sum(k[j] for j in k if A[i, j] == -1)
                    for i in k
                }
                budgets = [sum(row[i] * extra[i] for i in k) - 1 for row in rows]
                if min(budgets) < 0:
                    continue
                for i, j in product(k, repeat=2):
                    if A[i, j] != -1:
                        continue
                    for a in range(
                        1 + min(b // (2 * t[i]) for b, t in zip(budgets, rows))
                    ):
                        for b in range(
                            1
                            + min(
                                (c - 2 * t[i] * a) // (2 * t[j])
                                for c, t in zip(budgets, rows)
                            )
                        ):
                            pair = start[i] + 2 * a, start[j] + 2 * b
                            out[2].add(pair)
                            if k[i] > 1:
                                out[3].add(pair)
    print(
        "Supports", total, "primitive envelopes", len(out[2]), len(out[3]), flush=True
    )
    assert (total, len(out[2]), len(out[3])) == (24, 2210, 899)
    assert not main_rows
    return out


@lru_cache(None)
def schur(p, c):
    F = GF(p)
    T = PolynomialRing(F, "t")
    t = T.gen()
    n = len(c)
    x = [t * a for a in c[::-1]]
    # Duality reverses the simple letters. The GL alphabet begins
    # with 1 and continues with successive products of the x.
    # Differentiate each noninitial alphabet letter independently.
    # Its Euler moment matrix differs from the simple-root one by
    # a unimodular affine transformation and common monomial.
    zero = T.zero(), [T.zero()] * n, [[T.zero()] * n for i in range(n)]
    one = T.one(), zero[1], zero[2]

    def plus(a, b, s=1):
        return (
            a[0] + s * b[0],
            [x + s * y for x, y in zip(a[1], b[1])],
            [[x + s * y for x, y in zip(r, t)] for r, t in zip(a[2], b[2])],
        )

    def times(a, b):
        x, g, U = a
        y, h, V = b
        return (
            x * y,
            [x * j + y * i for i, j in zip(g, h)],
            [
                [
                    x * V[i][j] + y * U[i][j] + g[i] * h[j] + g[j] * h[i]
                    for j in range(n)
                ]
                for i in range(n)
            ],
        )

    @lru_cache(None)
    def H(j, d):
        if d < 0:
            return zero
        if j == 0 or d == 0:
            return one
        mon = prod(x[:j])
        g = [mon if i == j - 1 else T.zero() for i in range(n)]
        A = [g if i == j - 1 else zero[1] for i in range(n)]
        return plus(H(j - 1, d), times((mon, g, A), H(j, d - 1)))

    def jt(shape):
        m = len(shape)
        return matrix(T, m, m, lambda i, j: H(n, shape[i] - i + j)[0]).det()

    def strip(f):
        v = int(f.valuation())
        return f.shift(-v) * (f[v] ** (-1))

    def pol(u, v):
        a = u + v
        f, g, A = plus(times(H(n, a), H(n, u)), times(H(n, a + 1), H(n, u - 1)), -1)
        G = matrix(T, [[f] + g] + [[s] + r for s, r in zip(g, A)]).det()
        # Added first or last endpoint = fundamental column of height
        # n or 1 on the dual. Subtract the highest vertical strip.
        D = [a, u] + [0] * (n - 1)

        def layer(h):
            # Sum all nontop vertical strips before stripping one
            # common unit. Individual constituents have different tops.
            ans = T.zero()
            for mask in product([0, 1], repeat=n + 1):
                if sum(mask) != h or all(mask[:h]):
                    continue
                lam = [s + b for s, b in zip(D, mask)]
                if lam == sorted(lam, reverse=True):
                    ans += jt(lam)
            return ans

        return list(map(strip, [G, f, layer(n), layer(1)]))

    return pol


@lru_cache(None)
def targets(p, c):
    n = len(c)
    C = matrix(ZZ, n, n, lambda i, j: 2 * int(i == j) - int(abs(i - j) == 1))
    inv = C.inverse()
    result = {}
    for q in product(range(13), repeat=2):
        v = (0,) * (n - 2) + q
        e = inv * (vector(v) + vector(v[::-1]))
        result[q] = (
            int(sum(e)),
            prod(pow(x, int(j), p) for x, j in zip(c, e)) % p,
            sum(x * j for x, j in zip(c, v)) % p,
        )
    return result


def poss(f, p, c):
    data = targets(p, c)
    bound = max(x[0] for x in data.values())
    left = {(0, 1, 0)}
    for g, n in sorted(f.factor(), key=lambda v: -v[0].degree()):
        k = int(g.degree())
        x, y = int(g[k] / g[0]), int(g[1] / g[0])
        left = {
            (d + k * i, h * pow(x, i, p) % p, (u + i * y) % p)
            for d, h, u in left
            for i in range(min(n, (bound - d) // k) + 1)
        }
        if len(left) > 20000:
            return set(data)
    return {q for q, key in data.items() if key in left}


def audit(n, pairs):
    bases = TESTS if n == 3 else [(1009, (2, 3)), (1013, (7, 19))]
    for j, (u, v) in enumerate(sorted(pairs)):
        rows = [[poss(f, p, c) for f in schur(p, c)(u, v)] for p, c in bases]
        ours = [set.intersection(*G) for G in zip(*rows)]
        theirs = (
            main.ordinary(u, v)
            if n == 2
            else [
                set.intersection(*G)
                for G in zip(*(allowed(u, v, p, c) for p, c in bases))
            ]
        )
        assert all(x <= y for x, y in zip(ours, theirs)), (n, u, v, ours, theirs)
        if not j % 250:
            print("rank", n, "checked", j + 1, flush=True)
    print("rank", n, "all", len(pairs), "primitive pairs passed", flush=True)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument(
        "--quick", action="store_true", help="Only small and extreme labels"
    )
    cli.add_argument("--rank", type=int, choices=[2, 3])
    opt = cli.parse_args()
    for n, pairs in inputs().items():
        if opt.rank and n != opt.rank:
            continue
        if opt.quick:
            pairs = {
                (1, 1),
                (2, 2),
                max(pairs),
                max(pairs, key=lambda t: t[::-1]),
                max(pairs, key=sum),
            }
        audit(n, pairs)
