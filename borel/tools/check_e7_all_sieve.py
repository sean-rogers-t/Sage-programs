"""Finite proof of the width test in E7_ALL_SIEVE.md, using connected ranks at most five.

Run sage -python tools/check_e7_all_sieve.py [--alternate] [SUPPORT ...]
from borel. The optional alternate pair gives different modular tests.
See the note for the prior determinant and cyclotomic inputs.
"""
import argparse
import collections as co
import functools as ft
import itertools as I
import math
from sage.all import matrix, ZZ
from check_wall_end_finish import alt, div, determinant

V = set(range(1, 8))
E = ((1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7))
N = lambda v: {b if v == a else a for a, b in E if v in [a, b]}
C = [[2 * int(i == j) - int(j in N(i)) for j in sorted(V)] for i in sorted(V)]
D = [
    [4, 4, 6, 8, 6, 4, 2],
    [4, 7, 8, 12, 9, 6, 3],
    [6, 8, 12, 16, 12, 8, 4],
    [8, 12, 16, 24, 18, 12, 6],
    [6, 9, 12, 18, 15, 10, 5],
    [4, 6, 8, 12, 10, 8, 4],
    [2, 3, 4, 6, 5, 4, 3],
]
assert all(
    sum(C[i][k] * D[k][j] for k in range(7)) == 2 * int(i == j)
    for i in range(7)
    for j in range(7)
)


def simple(S):
    known = set(S)
    inc = []
    while known != V:
        c = {min(V - known)}
        while True:
            a = set().union(*map(N, c)) - known - c
            if a:
                c |= a
            else:
                break
        known |= c
        attach = [(i, j) for i in S for j in N(i) & c]
        if (
            len(attach) != 1
            or max(len(N(j) & c) for j in c) > 2
            or len(N(attach[0][1]) & c) > 1
        ):
            return False
        inc.append(attach[0][0])
    return len(set(inc)) == len(inc)


def cases():
    for n in range(2, 7):
        for S in I.combinations(sorted(V), n):
            if simple(S):
                continue
            yield "".join(map(str, S)), S


@ft.lru_cache(None)
def paths(i, j, prev=0):
    if i == j:
        return (i,)
    for k in N(i) - {prev}:
        p = paths(k, j, i)
        if p:
            return (i,) + p
    return ()


@ft.lru_cache(None)
def forest(S, T):
    """All path-layer lists for powers of two on the omitted positions.
    +i: omitted active attached to i in T. Zero: unattached omitted active.
    -i: omitted inactive first step from i in T.
    """
    assert set(T) & set(S)
    D = V - set(T)
    cases = co.defaultdict(list)
    for j in D:
        for i in S:
            p = paths(i, j)
            if any((k in S) and (k in D) for k in p[1:]):
                continue
            sub = tuple(k for k in p if k in D)
            if not sub:
                continue
            if i in D and len(sub) != len(p):
                continue
            if sub not in cases[j]:
                cases[j].append(sub)
    ans = {}
    for order in I.permutations(D):
        cost = {v: 1 << k for k, v in enumerate(order)}
        dp = {j: min((sum(cost[u] for u in a), a) for a in cases[j]) for j in D}
        # Recheck every cost directly against the minimum over all sources.
        assert all(
            dp[j][0] == min(sum(cost.get(u, 0) for u in paths(i, j)) for i in S)
            for j in D
        )
        far = max(D, key=lambda j: dp[j][0])
        assert len({r for r, p in dp.values()}) == len(dp)
        ct = []
        for j, (d, p) in dp.items():
            if j == far:
                continue
            ix = N(p[0]) & set(T)
            i = next(iter(ix)) if ix else 0
            assert len(ix) <= 1
            assert all(not (N(k) & set(T)) for k in p[1:])
            if p[0] not in S:
                assert i
            ct.append(i if p[0] in S else -i)
        ans[tuple(sorted(ct))] = order
    return ans


def caps(S, i):
    F = forest(S, (i,))
    out = []
    for parity in [1, 0]:

        def power(k):
            if k < 0:
                return 1 - parity
            return parity + int(k > 0)

        out.append(min(sum(map(power, row)) for row in F))
    return tuple(out)


def ends(S):
    return tuple(
        tuple(sum(D[j - 1][i - 1] for j in J) for i in S) for J in [(1,), (2,), (7,)]
    )


@ft.lru_cache(None)
def inactive(S, b):
    """One free inactive letter. Its predecessor is charged together with it."""
    rest = V - {b}
    best = 6
    seq = {j: [paths(i, j) for i in S] for j in V}
    for perm in I.permutations(rest):
        cost = {i: 1 << k for k, i in enumerate(perm)}
        cost[b] = 0
        route = {j: min((sum(cost[k] for k in q), q) for q in seq[j]) for j in V}
        far = max(route.values())
        if far[0] == route[b][0]:
            continue
        h = route[b][1][-2]
        assert len({a for a, p in route.values()}) == 6
        assert route[h][1] + (b,) == route[b][1]
        cap = sum(
            len(N(b) & set(q)) == 1
            for j, (t, q) in route.items()
            if j != b and j != h and t < far[0]
        )
        best = min(best, cap)
        if best == 0:
            break
    assert best <= 4
    return best


@ft.lru_cache(None)
def cap(S, i):
    if i not in S:
        h = inactive(S, i)
        return h, h
    return caps(S, i)


@ft.lru_cache(None)
def allowed(S, i):
    # A free active node can have a neighbor carrying an inactive A1 leaf.
    if i in S and N(i) <= set(S) and any(N(k) == {j} for j in N(i) for k in V - set(S)):
        return (3, 4)
    return ()


@ft.lru_cache(None)
def params(S, i, d):
    k = 0
    l = cap(S, i)[int(d % 2 == 0)]
    if i in S:
        k = min(sum(j >= 0 for j in row) for row in forest(S, (i,)))
    orders = tuple(a for a in allowed(S, i) if (d + 1) % a == 0)
    return l, k, orders


@ft.lru_cache(None)
def profiles(S, i, d):
    l, k, o = params(S, i, d)
    return subprofs(l, k, o)


@ft.lru_cache(None)
def subprofs(l, k, o):
    z = {(p, p) for p in range(l + 1)}
    for n in o:
        a, b = {3: (2, 1), 4: (2, 0)}[n]
        z = {(x + a * t, y + b * t) for x, y in z for t in range(k + 1)}
    return tuple(sorted(z))


@ft.lru_cache(None)
def sup(S, i):
    if i not in S:
        return cap(S, i)[0]
    return max(e - d for d in range(1, 13) for e, l in profiles(S, i, d))


def profile_counts(S):
    m = [sup(S, i) for i in sorted(V)]
    R = ends(sorted(V))
    # A loss >= d_i - 12 follows by reducing d_i to [1,12] in its residue class.
    slots = []
    for i in sorted(V):
        budget = min((sum(x * y for x, y in zip(m, r)) - 1) // r[i - 1] for r in R)
        vals = []
        for d in range(1 if i in S else 0, max(1, budget + 13) if i in S else 1):
            vals += [
                (d, e, l) for e, l in profiles(S, i, d) if m[i - 1] + d - e <= budget
            ]
        slots.append(vals)
    return slots


TESTS = [
    (1009, (2, 3, 7, 11, 17, 19)),
    (1013, (5, 17, 37, 71, 83, 89)),
    (1019, (11, 23, 53, 79, 109, 127)),
    (1031, (19, 29, 43, 131, 31, 139)),
]


@ft.lru_cache(None)
def invdata(t, typ):
    C = matrix(ZZ, t, t, lambda i, j: 2 * int(i == j) - int(abs(i - j) == 1))
    if typ:
        C[t - 1, t - 2] = C[t - 2, t - 1] = 0
        C[t - 1, t - 3] = C[t - 3, t - 1] = -1
    inv = C.inverse()

    def rev(i):
        if not typ:
            return t - 1 - i
        if t % 2 and i >= t - 2:
            return 2 * t - 3 - i
        return i

    assert all(inv[i, j] + inv[i, rev(j)] in ZZ for i in range(t) for j in range(t))
    return [[int(inv[i, j] + inv[i, rev(j)]) for j in range(t)] for i in range(t)]


def inv(q, typ, p, c):
    E = invdata(len(q), typ)
    a = [sum(x * y for x, y in zip(row, q)) for row in E]
    return sum(a), math.prod(pow(v, b, p) for v, b in zip(c, a)) % p


def shape(T):
    n = len(T)
    if not all(set(paths(i, T[0])).issubset(T) for i in T):
        return None
    if max(len(N(i) & set(T)) for i in T) == 3:
        if n == 4:
            return True, (2, 4, 3, 5)
        if n == 5:
            return True, (1, 3, 4, 2, 5) if 1 in T else (6, 5, 4, 2, 3)
        raise AssertionError
    i = min(k for k in T if len(N(k) & set(T)) == 1)
    j = next(k for k in T if i != k and len(N(k) & set(T)) == 1)
    return False, paths(i, j)


@ft.lru_cache(None)
def faces(S):
    out = []
    for n in range(2, 6):
        for T in I.combinations(sorted(V), n):
            if not (set(T) & set(S)):
                continue
            item = shape(T)
            if item:
                typ, order = item
                assert set(order) == set(T)
                # D notation uses the fork tips in the last two places.
                assert all(
                    (b in N(a))
                    == (
                        i + 1 == j
                        and not (typ and j == n - 1)
                        or typ
                        and i == n - 3
                        and j == n - 1
                    )
                    for j, b in enumerate(order)
                    for i, a in enumerate(order[:j])
                )
                out.append((typ, order))
    return out


@ft.lru_cache(1000)
def factor(w, typ, term, j):
    # This uses the normalized alternant jets from check_wall_end_finish.
    # Bound every input to the int64 arrays, including the raised weight.
    assert max(w) <= 100
    p, c = TESTS[j]
    t = len(w)
    c = c[:t]

    def val(b):
        return alt(b, typ, p, c)[t, t]

    if term == "G":
        g = determinant(w, typ, p, c)
    else:
        den = val((0,) * t)
        if term == "F":
            g = div(val(w), den)
        else:
            e = tuple(int(i == abs(term) - 1) for i in range(t))
            g = div(val(e), den)
            if term < 0:
                g = g * div(val(w), den) - div(
                    val(tuple(a + b for a, b in zip(e, w))), den
                )
        if not g:
            return None
        g = g.shift(-int(g.valuation()))
    if not g:
        return None
    triples = {(0, 1, 0)}
    for f, e in sorted(g.factor(), key=lambda r: -int(r[0].degree())):
        d = int(f.degree())
        h = int(f[d] / f[0])
        l = int(f[1] / f[0])
        for _ in range(e):
            triples |= {(x + d, y * h % p, (z + l) % p) for x, y, z in triples}
            if len(triples) > 20000:
                return None
    return triples


@ft.lru_cache(40000)
def testtrip(q, typ, j):
    p, c = TESTS[j]
    u = tuple(h[0] for h in q)
    n, h = inv(u, typ, p, c)
    return (n, h, sum(x[1] * y for x, y in zip(q, c)) % p)


@ft.lru_cache(10000)
def termopts(w, typ, term, dims):
    # individual projections only; None means permissive
    if math.prod(len(v) for v in dims) > 200000:
        return None
    ans = None
    for j in range(2):
        triples = factor(w, typ, term, j)
        if triples is None:
            continue
        base = I.product(*dims) if ans is None else ans
        ans = tuple(x for x in base if testtrip(x, typ, j) in triples)
        assert ((0, 0),) * len(w) in ans
        if len(ans) <= 1:
            break
    return ans


def simpleterm(w, typ, term, dims):
    z = ((0, 0),) * len(w)
    if isinstance(term, int) and term > 0:
        return [z, tuple((int(i == term - 1),) * 2 for i in range(len(w)))]
    return termopts(w, typ, term, dims)


@ft.lru_cache(8000)
def allok(S, typ, T, w):
    dims = tuple(profiles(S, i, d) for i, d in zip(T, w))
    if not any(len(v) > 1 for v in dims):
        return {tuple((0, 0) for i in T)}
    G = simpleterm(w, typ, "G", dims)
    if G is None:
        return None
    rows = forest(S, T)
    common = None
    spaces = tuple(set(x) for x in dims)
    for terms in rows:
        ok = G
        fail = False
        for i in set(terms):
            sub = []
            if i >= 0:
                sub.append("F")
            if i:
                sub.append((1 + T.index(abs(i))) * (1 if i > 0 else -1))
            for t in sub:
                c = simpleterm(w, typ, t, dims)
                if c is None:
                    fail = True
                    break
                if len(c) == 1:
                    continue
                for _ in range(terms.count(i)):
                    if len(ok) * len(c) > 50000:
                        fail = True
                        break
                    tmp = set()
                    for p in ok:
                        for q in c:
                            u = tuple((a + x, b + y) for (a, b), (x, y) in zip(p, q))
                            if all(x in K for x, K in zip(u, spaces)):
                                tmp.add(u)
                    ok = tmp
            if fail:
                break
        if fail:
            continue
        common = set(ok) if common is None else (set(ok) & common)
        assert ((0, 0),) * len(w) in common
        if len(common) == 1:
            break
    return common


def sweep(S, order):
    slots = profile_counts(S)
    if any(not g for g in slots):
        return 0, [0] * 8, []
    avail = []
    for i, k in enumerate(slots, 1):
        entries = co.defaultdict(list)
        for d, a, l in k:
            entries[d].append((a, l))
        avail.append(entries)
    R = ends(tuple(sorted(V)))
    m = [sup(S, i) for i in sorted(V)]
    budget = tuple(sum(x * y for x, y in zip(m, r)) - 1 for r in R)
    checks = co.defaultdict(list)
    for typ, T in faces(S):
        ix = max(order.index(i) for i in T) if len(T) <= 4 else 6
        checks[ix].append((typ, T))
    chosen = {}
    stats = [0] * 8
    left = []

    def rec(pos, bud):
        stats[pos] += 1
        if pos == 7:
            left.append(tuple(chosen[i] for i in sorted(V)))
            return
        i = order[pos]
        maxcost = min(a // r[i - 1] for a, r in zip(bud, R))
        for d, vals in avail[i - 1].items():
            good = [q for q in vals if d + m[i - 1] - q[0] <= maxcost]
            if not good:
                continue
            for typ, T in checks[pos]:
                if not good:
                    break
                if all(q[0] == 0 for q in good) and all(
                    chosen[j][1][0] == 0 for j in T if j != i
                ):
                    continue
                w = tuple(d if j == i else chosen[j][0] for j in T)
                opts = allok(S, typ, T, w)
                if opts is None:
                    continue
                good = [
                    q
                    for q in good
                    if tuple(q if j == i else chosen[j][1] for j in T) in opts
                ]
            for q in good:
                cost = d + m[i - 1] - q[0]
                chosen[i] = d, q
                rec(pos + 1, tuple(a - cost * r[i - 1] for a, r in zip(bud, R)))

    rec(0, budget)
    return len(left), stats, left


def choose_order(S):
    slots = profile_counts(S)
    # Prefer small initial candidate sets and an already attached node.
    best = None
    for perm in I.permutations(sorted(V)):
        score = 0
        for k, i in enumerate(perm):
            if k and not (N(i) & set(perm[:k])):
                score += 2000
            score += (7 - k) * len(slots[i - 1])
        if not best or score < best[0]:
            best = score, perm
    return best[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("supports", nargs="*")
    args = parser.parse_args()
    if args.alternate:
        TESTS[:] = TESTS[2:]
    rows = dict(cases())
    assert len(rows) == 103
    assert sum(bool(allowed(S, i)) for S in rows.values() for i in S) == 11
    total = [0] * 8
    count = 0
    for nm in args.supports or rows:
        S = rows[nm]
        order = choose_order(S)
        n, stats, left = sweep(S, order)
        print(nm, "".join(map(str, order)), *stats, flush=True)
        assert n == 0, (nm, left[:5])
        total = [i + j for i, j in zip(total, stats)]
        count += 1
    print("E7 mixed supports:", count)
    print("Prefixes by length including the empty one:", *total)
    print("Widths excluded for every tested support.")


if __name__ == "__main__":
    main()
