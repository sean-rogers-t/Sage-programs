"""Width certificate for mixed E8 supports. Run with sage -python.

See E8_ALL_SIEVE.md for hypotheses and correctness. Only the root -1 is
permitted on a complementary edge. Costs come from arrival order.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import prod
from sage.all import matrix, ZZ
from check_wall_end_finish import alt, div, determinant

V = frozenset(range(1, 9))
E = ("13", "34", "24", "45", "56", "67", "78")
N = {i: frozenset(int(a) for e in E if str(i) in e for a in e if int(a) != i) for i in V}
C = matrix(ZZ, [[2 * (i == j) - (j in N[i]) for j in sorted(V)] for i in sorted(V)])
R = tuple(tuple(map(int, C.inverse()[j - 1])) for j in (1, 2, 8))
assert R == ((4, 5, 7, 10, 8, 6, 4, 2), (5, 8, 10, 15, 12, 9, 6, 3), (2, 3, 4, 6, 5, 4, 3, 2))


def simple(S):
    left = V - set(S)
    parents = set()
    while left:
        B = {min(left)}
        while more := (left - B) & set.union(*(set(N[i]) for i in B)):
            B |= more
        left -= B
        edges = [(i, j) for j in B for i in N[j] & set(S)]
        if len(edges) != 1 or any(len(N[j] & B) > 2 for j in B):
            return False
        i, j = edges[0]
        if i in parents or len(N[j] & B) > 1:
            return False
        parents.add(i)
    return True


def supports():
    # Full support has a simple vertex.
    for n in range(2, 8):
        for S in combinations(sorted(V), n):
            if not simple(S):
                yield "".join(map(str, S)), S


@lru_cache(None)
def forest(S, T):
    """All distinct omitted layers by ordering the positive path distances.
    0, +i, -i denote f, f L_i, f L_i - f_i^+ in local diagram order.
    """
    B = set(T)
    assert B & set(S)
    first = {}
    seen = set()
    rows = set()

    def grow(remaining, row):
        # first[j] tells the layer of the cheapest route to j if a step
        # to j were made now. Active and adjacent steps have fixed type.
        state = (remaining, tuple(first.get(j) for j in sorted(remaining)), row)
        if state in seen:
            return
        seen.add(state)
        if len(remaining) == 1:
            assert all(j in first for j in remaining)
            rows.add(row)
            return
        for j in remaining:
            if j not in first:
                continue
            adds = (N[j] & remaining) - first.keys()
            for u in adds:
                first[u] = first[j]
            grow(remaining - {j}, tuple(sorted(row + (first[j],))))
            for u in adds:
                del first[u]

    for j in V - B:
        A = N[j] & B
        assert len(A) <= 1
        if A:
            first[j] = (1 + T.index(next(iter(A)))) * (1 if j in S else -1)
        elif j in S:
            first[j] = 0
    grow(V - B, ())
    assert rows
    return tuple(sorted(rows))


@lru_cache(None)
def inactive(S, b):
    """b is free and tied with the first of its neighbors h to arrive."""
    best = 7
    order = []
    paths = {}
    source = set(S)

    def grow(left):
        nonlocal best
        if not left:
            if order[-1] == b:
                return
            h = order[order.index(b) - 1]
            assert paths[b] == paths[h] | {b}
            cap = sum(len(paths[j] & N[b]) == 1 for j in order[:-1] if j not in {b, h})
            best = min(best, cap)
            return
        for j in left:
            if j == b:
                continue
            if j in source:
                paths[j] = {j}
            else:
                p = next((k for k in order if k in N[j]), None)
                if p is None:
                    continue
                paths[j] = paths[p] | {j}
            order.append(j)
            if b in left and j in N[b]:
                paths[b] = paths[j] | {b}
                order.append(b)
                grow(left - {j, b})
                order.pop()
            else:
                grow(left - {j})
            order.pop()
            if best == 0:
                return

    grow(V)
    assert best <= 5
    return best


@lru_cache(None)
def bounds(S, i):
    if i not in S:
        return (inactive(S, i),)
    rows = forest(S, (i,))
    return tuple(
        min(sum(b + (j > 0) if j >= 0 else 1 - b for j in row) for row in rows)
        for b in (0, 1)
    )


def tables(S):
    m = {}
    for i in V:
        t = bounds(S, i)
        m[i] = max(t[0] - 2, t[1] - 1) if i in S else t[0]
    initial = tuple(sum(r[j - 1] * m[j] for j in V) - 1 for r in R)
    table = {}
    for i in V:
        limit = min(a // r[i - 1] for a, r in zip(initial, R))
        table[i] = [
            (d, u, m[i] + d - u)
            for d in (range(1, limit + 3) if i in S else (0,))
            for u in range(bounds(S, i)[d % 2] + 1)
            if m[i] + d - u <= limit
        ]
    return initial, table


def shape(B):
    s = len(B)
    if sum(len(N[j] & B) for j in B) != 2 * s - 2:
        return None
    fork = any(len(N[j] & B) == 3 for j in B)
    if fork:
        if s == 4:
            T = (2, 4, 3, 5)
        elif s == 5:
            T = (1, 3, 4, 2, 5) if 1 in B else (6, 5, 4, 2, 3)
        elif s == 6 and 7 in B:
            T = (7, 6, 5, 4, 2, 3)
        else:
            # The connected E6 subdiagram is not needed.
            assert B == set(range(1, 7))
            return None
    else:
        i = min(j for j in B if len(N[j] & B) == 1)
        T = (i,)
        while B - set(T):
            T += (next(iter((N[T[-1]] & B) - set(T))),)
    assert set(T) == B
    assert all(
        (b in N[a]) == (i == j - (2 if fork and j == s - 1 else 1))
        for j, b in enumerate(T) for i, a in enumerate(T[:j])
    )
    return fork, T


def cells():
    for s in range(2, 7):
        for B in combinations(sorted(V), s):
            v = shape(set(B))
            if v is not None:
                yield v


TESTS = [
    (1009, (2, 3, 7, 11, 17, 19)),
    (1013, (5, 17, 37, 71, 83, 89)),
    (1019, (11, 23, 53, 79, 109, 127)),
    (1031, (19, 29, 43, 131, 31, 139)),
]


@lru_cache(None)
def invdata(s, fork):
    M = matrix(ZZ, s, s, lambda i, j: 2 * (i == j) - (abs(i - j) == 1))
    if fork:
        M[s - 1, s - 2] = M[s - 2, s - 1] = 0
        M[s - 1, s - 3] = M[s - 3, s - 1] = -1
    inv = M.inverse()

    def rev(i):
        if not fork:
            return s - 1 - i
        if s % 2 and i >= s - 2:
            return 2 * s - 3 - i
        return i

    assert all(inv[i, j] + inv[i, rev(j)] in ZZ for i in range(s) for j in range(s))
    return tuple(tuple(int(inv[i, j] + inv[i, rev(j)]) for j in range(s)) for i in range(s))


@lru_cache(200000)
def signature(v, fork, j):
    p, c = TESTS[j]
    a = tuple(sum(x * y for x, y in zip(row, v)) for row in invdata(len(v), fork))
    return sum(a), prod(pow(z, b, p) for z, b in zip(c, a)) % p, sum(x * y for x, y in zip(c, v)) % p


@lru_cache(4000)
def triples(w, fork, term, j):
    """Degree, leading coefficient and linear term of a possible divisor."""
    assert max(w) <= 100
    p, c = TESTS[j]
    s = len(w)
    c = c[:s]

    def val(b):
        return alt(b, fork, p, c)[s, s]

    if term == "G":
        g = determinant(w, fork, p, c)
    else:
        den = val((0,) * s)
        g = div(val(w), den)
        if term != "F":
            assert term < 0
            e = tuple(int(i == -term - 1) for i in range(s))
            g = g * div(val(e), den) - div(val(tuple(a + b for a, b in zip(e, w))), den)
        if not g:
            return None
        g = g.shift(-int(g.valuation()))
    if not g:
        return None
    options = {(0, 1, 0)}
    for f, m in sorted(g.factor(), key=lambda r: -int(r[0].degree())):
        d = int(f.degree())
        h = int(f[d] / f[0])
        l = int(f[1] / f[0])
        for _ in range(m):
            options |= {(x + d, y * h % p, (z + l) % p) for x, y, z in options}
            if len(options) > 20000:
                return None
    return options


@lru_cache(20000)
def parts(w, fork, term, dims):
    s = len(w)
    zero = (0,) * s
    if isinstance(term, int) and term > 0:
        return zero, tuple(int(i == term - 1) for i in range(s))
    if prod(a + 1 for a in dims) > 200000:
        return None
    opts = None
    for j in range(2):
        table = triples(w, fork, term, j)
        if table is None:
            continue
        base = product(*(range(a + 1) for a in dims)) if opts is None else opts
        opts = tuple(v for v in base if signature(v, fork, j) in table)
        assert zero in opts
        if len(opts) == 1:
            break
    return opts


@lru_cache(40000)
def viable(S, fork, T, w):
    """Necessary label vectors. Every skipped test is permissive."""
    dims = tuple(bounds(S, i)[d % 2] for i, d in zip(T, w))
    if not any(dims):
        return {(0,) * len(T)}
    if max(w) > 100:
        return None
    G = parts(w, fork, "G", dims)
    if G is None:
        return None
    common = None
    for row in forest(S, T):
        ok = G
        for i in set(row):
            for t in (["F"] if i >= 0 else []) + ([i] if i else []):
                c = parts(w, fork, t, dims)
                if c is None:
                    ok = None
                    break
                if len(c) == 1:
                    continue
                for _ in range(row.count(i)):
                    if len(ok) * len(c) > 50000:
                        ok = None
                        break
                    ok = {
                        u for p in ok for q in c for u in (tuple(x + y for x, y in zip(p, q)),)
                        if all(a <= b for a, b in zip(u, dims))
                    }
                if ok is None:
                    break
            if ok is None:
                break
        if ok is None:
            continue
        common = set(ok) if common is None else common & set(ok)
        assert (0,) * len(T) in common
        if len(common) == 1:
            break
    return common


def choose(table):
    @lru_cache(None)
    def gather(B):
        if not B:
            return 0, ()
        return min(
            (cost + (9 - len(B)) * len(table[i]) + (2000 if prior and not (N[i] & B) else 0),
             prior + (i,))
            for i in B for cost, prior in [gather(B - {i})]
        )

    return gather(V)[1]


def sweep(S):
    budget, table = tables(S)
    stats = [0] * 9
    rejected = [0] * 7
    left = []
    if not all(table.values()):
        return (), stats, rejected, left
    order = choose(table)
    checks = defaultdict(list)
    for fork, T in cells():
        if set(T) & set(S):
            pos = max(order.index(i) for i in T) if len(T) < 5 else 7
            checks[pos].append((fork, T))
    chosen = {}

    def visit(k, bud):
        stats[k] += 1
        if k == 8:
            left.append(tuple(chosen[j] for j in sorted(V)))
            return
        i = order[k]
        limit = min(a // r[i - 1] for a, r in zip(bud, R))
        for d, u, cost in table[i]:
            if cost > limit:
                continue
            chosen[i] = d, u
            for fork, T in checks[k]:
                w, v = map(tuple, zip(*(chosen[j] for j in T)))
                if not any(v):
                    continue
                opts = viable(S, fork, T, w)
                if opts is not None and v not in opts:
                    rejected[len(T)] += 1
                    break
            else:
                visit(k + 1, tuple(a - cost * r[i - 1] for a, r in zip(bud, R)))

    visit(0, budget)
    return order, stats, rejected, left


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("supports", nargs="*")
    args = parser.parse_args()
    if args.alternate:
        TESTS[:] = TESTS[2:]
    rows = dict(supports())
    assert len(rows) == 225
    stats = [0] * 9
    rejects = [0] * 7
    missing = []
    for name in args.supports or rows:
        order, steps, excluded, left = sweep(rows[name])
        print(name, "".join(map(str, order)), *steps, flush=True)
        if left:
            print("remaining", name, len(left), left[:5], flush=True)
            missing.append(name)
        stats = [a + b for a, b in zip(stats, steps)]
        rejects = [a + b for a, b in zip(rejects, excluded)]
    print("Mixed supports:", len(args.supports or rows))
    print("Prefixes by assigned positions:", *stats)
    print("Rejected by retained ranks 2..6:", *rejects[2:])
    assert not missing, missing
    print("Width verified on all requested supports.")


if __name__ == "__main__":
    main()
