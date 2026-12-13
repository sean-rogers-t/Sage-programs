"""Independent D4-face check. Run with sage -python -B.

Use orthogonal signed permutations, logarithmic Hessians before Weyl
division, and the positive minuscule tensor decomposition of each layer.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from math import prod
import numpy as np
from sage.all import GF, ZZ, PolynomialRing, matrix, identity_matrix, vector


@lru_cache(None)
def data(n):
    # Delete 1, and also 8 for E8. Retained D in order 2,4,3,5,...
    I = identity_matrix(ZZ, n)
    R = matrix(
        [
            I.row(n - 2) + I.row(n - 1),
            I.row(n - 3) - I.row(n - 2),
            I.row(n - 2) - I.row(n - 1),
        ]
        + [I.row(i) - I.row(i + 1) for i in range(n - 4, -1, -1)]
    ).transpose()
    C = R.transpose() * R
    perms = list(permutations(range(n)))
    parity = [
        (-1) ** sum(x > y for j, x in enumerate(perm) for y in perm[j + 1 :])
        for perm in perms
    ]
    diag = np.array([v for v in product((-1, 1), repeat=n) if prod(v) == 1])
    sign = np.repeat(parity, len(diag))
    RI = np.array(2 * R.inverse(), dtype=np.int64)
    idx = np.array(perms)

    def loss(w):
        sh = RI.T @ np.array(w, dtype=np.int64)
        v = sh[idx][:, None, :] * diag
        T = (sh - v.reshape(-1, n)) @ RI.T
        assert not np.any(T % 4)
        return T // 4

    return C, loss, sign


@lru_cache(None)
def evaluator(n, p, c):
    C, loss, sign = data(n)
    T = PolynomialRing(GF(p), "t")
    t = T.gen()
    powers = np.array([[pow(x, j, p) for j in range(256)] for x in c], dtype=np.int64)

    def num(w, jet=False):
        ex = loss(np.array(w, dtype=np.int64) + 1)
        assert ex.min() >= 0 and ex.max() < 256
        d = ex.sum(axis=1)
        wt = sign.copy()
        for i in range(n):
            wt = wt * powers[i, ex[:, i]] % p

        def series(v):
            assert p * len(d) < 2**53
            return T(np.bincount(d, weights=v % p).astype(np.int64).tolist())

        f = series(wt)
        if not jet:
            return f
        g = vector(T, [series(wt * z) for z in ex.T])
        h = matrix(T, n, n, lambda i, j: series(wt * ex[:, i] * ex[:, j]))
        return f, f * h - g.column() * g.row()

    D, Q = num((0,) * n, True)
    return T, num, D, Q


@lru_cache(None)
def factors(n, w, p, c, idx):
    T, num, D, Q = evaluator(n, p, c)
    if idx == -1:
        N, P = num(w, True)
        a = (D**2 * P - N**2 * Q).det()
        b = N ** (n - 1) * D ** (3 * n + 1)
    else:
        C, loss, sign = data(n)
        shifts = np.unique(loss(np.eye(n, dtype=np.int64)[idx]), axis=0)
        assert len(shifts) == (n * 2 if idx == n - 1 else 2 ** (n - 1))
        a = T.zero()
        for v in shifts:
            if not v.any():
                continue
            h = vector(w) + identity_matrix(ZZ, n).row(idx) - C * vector(v.tolist())
            if min(h) < 0:
                continue
            a += (
                prod(pow(x, int(k), p) for x, k in zip(c, v))
                * T.gen() ** int(sum(v))
                * num(tuple(h))
            )
        b = D
    f, r = a.quo_rem(b)
    assert not r and f
    f = f.shift(-int(f.valuation()))
    return tuple(
        (int(g.degree()), int(g[g.degree()] / g[0]), int(g[1] / g[0]))
        for g, m in f.factor()
        for _ in range(m)
    )


def possible_tail(target, items, p):
    d, h, l = target

    def generate(part):
        out = {(0, 1, 0)}
        for j, b, u in part:
            out |= {(e + j, k * b % p, (t + u) % p) for e, k, t in out if e + j <= d}
            if len(out) > 1000000:
                return None
        return out

    parts = sorted(items, reverse=True)
    a, b = generate(parts[::2]), generate(parts[1::2])
    if a is None or b is None:
        return True
    return any((d - j, h * pow(k, -1, p) % p, (l - u) % p) in b for j, k, u in a)


def tail(case, left, last=False):
    r, active, sizes, rows, wt, bounds = case
    n = r - 1 if last else min(6, r - 1)
    nodes = [2, 4, 3] + list(range(5, n + 2))

    def lift(w):
        return tuple(w[active.index(j)] if j in active else 0 for j in nodes)

    C, loss, sign = data(n)
    w = lift(wt)
    star = [2, 1, 0] + list(range(3, n)) if n % 2 else list(range(n))
    # At odd D only the two spin nodes interchange.
    for p, cc in [
        (281, [5, 41, 13, 19, 3, 51]),
        (331, [13, 47, 3, 7, 113, 5]),
        (367, [121, 44, 9, 71, 8, 24]),
    ]:
        if not left:
            break
        c = tuple((cc + [56])[:n])

        def invariant(q):
            v = lift(q)
            exp = C.inverse() * vector([a + v[j] for a, j in zip(v, star)])
            return (
                int(sum(exp)),
                prod(pow(x, int(k), p) for x, k in zip(c, exp)) % p,
                sum(a * b for a, b in zip(v, c)) % p,
            )

        base = factors(n, w, p, c, -1)
        for idx in [2, n - 1] if n < r - 1 else [None]:
            terms = base + (factors(n, w, p, c, idx) if idx is not None else ())
            left = {q for q in left if possible_tail(invariant(q), terms, p)}
    if left and n < r - 1:
        return tail(case, left, True)
    return left


dual = data(4)[0].inverse()
layers = [0, 3, 2]


def instances():
    # Exhaust active connected trios by the simple-tail criterion.
    for rank in [6, 7, 8]:
        A = 2 * identity_matrix(ZZ, rank)
        for i, j in [(0, 2), (1, 3)] + [(i, i + 1) for i in range(2, rank - 1)]:
            A[i, j] = A[j, i] = -1
        inv = A.inverse()
        for leaves in [(1, 2), (1, 4), (2, 4)]:
            active = [leaves[0], 3, leaves[1]]

            def tail(i):
                todo = [i]
                for j in todo:
                    todo.extend(
                        k
                        for k in range(rank)
                        if A[j, k] == -1 and k not in todo + active
                    )
                return len(todo)

            sizes = tuple(map(tail, active))
            assert sum(sizes) == rank
            widths = []
            for j in (0, 1, rank - 1):
                opp = 5 - j if rank == 6 and j != 1 else j
                widths.append(tuple(int(6 * (inv[j, k] + inv[opp, k])) for k in active))
            for bits in product((0, 1), repeat=3):
                bounds = tuple(
                    (sizes[i] if not bits[i] else rank - sizes[i])
                    + (rank - sizes[i] if i == 1 else sizes[1])
                    - 2
                    for i in range(3)
                )
                # Strict width inequalities as a small integer simplex.
                start = tuple(1 if b else 2 for b in bits)
                budget = [
                    sum(a * (b - c) for a, b, c in zip(row, bounds, start)) - 1
                    for row in widths
                ]

                def visit(i, v, current):
                    if min(current) < 0:
                        return
                    if i == 3:
                        yield v
                        return
                    for k in range(
                        min(c // (2 * row[i]) for c, row in zip(current, widths)) + 1
                    ):
                        yield from visit(
                            i + 1,
                            v + (start[i] + 2 * k,),
                            [c - 2 * k * row[i] for c, row in zip(current, widths)],
                        )

                for w in visit(0, (), budget):
                    yield rank, tuple(i + 1 for i in active), sizes, tuple(
                        widths
                    ), w, bounds


@lru_cache(None)
def criterion(v, p, c):
    hi = 2 * dual * vector(v + (0,))
    return (
        int(sum(hi)),
        prod(pow(x, int(k), p) for x, k in zip(c, hi)) % p,
        sum(a * b for a, b in zip(v, c)) % p,
    )


@lru_cache(maxsize=1024)
def possible(w, i, p, c):
    terms = factors(4, w + (0,), p, c, -1 if i == 0 else layers[i - 1])
    answer = {(0, 1, 0)}
    for d, h, u in sorted(terms, reverse=True):
        answer |= {
            (a + d, b * h % p, (t + u) % p) for a, b, t in answer if a + d <= 200
        }
        if len(answer) > 100000:
            return None
    return answer


def combine(v, z, bounds):
    return {
        tuple(a + b for a, b in zip(x, y))
        for x in v
        for y in z
        if all(a + b <= c for a, b, c in zip(x, y, bounds))
    }


def verify(case):
    r, active, sizes, rows, w, bounds = case
    zero = (0, 0, 0)
    counts = (1, sizes[0] - 1, sizes[1] - 2, sizes[2] - 1)
    assert sum(counts) == r - 3
    cap = set(product(*(range(a + 1) for a in bounds)))
    assert criterion(bounds, 211, (1, 1, 1, 1))[0] <= 200
    parts = []
    for i, h in enumerate(counts):
        if not h:
            parts.append({zero})
            continue
        cand = cap
        for p, c in [
            (257, (13, 29, 46, 5)),
            (269, (81, 17, 31, 103)),
            (271, (7, 66, 99, 125)),
        ]:
            if len(cand) == 1:
                break
            test = possible(w, i, p, c)
            if test is not None:
                cand = {v for v in cand if criterion(v, p, c) in test}
        parts.append(cand)

    def fails(v):
        return all(sum(a * (b - c) for a, b, c in zip(row, v, w)) > 0 for row in rows)

    bad = {q for q in cap if fails(q)}
    for omit in range(1, 4):
        if not counts[omit]:
            continue
        valid = parts[0]
        for j in range(1, 4):
            for _ in range(counts[j] - int(j == omit)):
                valid = combine(valid, parts[j], bounds)
        bad &= valid
    return bad


def main():
    cases = list(instances())
    print(
        "Cases",
        len(cases),
        "distinct labels",
        len(set(c[4] for c in cases)),
        flush=True,
    )
    summary = Counter()
    for i, case in enumerate(sorted(cases, key=lambda c: (sum(c[4]), c[4]))):
        r, active, sizes, rows, w, bounds = case
        left = verify(case)
        if left:
            print("Residual", r, active, w, sorted(left), flush=True)
            summary[r, active] += 1
            assert not tail(case, left)
        if i % 500 == 0:
            print("Processed", i, flush=True)
    assert len(cases) == 4307 and len(set(c[4] for c in cases)) == 1109
    assert sum(summary.values()) == 14
    print("All exclusions passed. Cases requiring larger D faces", summary, flush=True)


if __name__ == "__main__":
    main()
