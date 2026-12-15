"""Independent E7 width reconstruction, using genuine character layers."""
from collections import defaultdict
from itertools import permutations, product, combinations
from functools import lru_cache
from math import prod

nodes = set("1234567")
edges = ("13", "34", "45", "56", "67", "24")
srt = lambda x: "".join(sorted(x))
nb = lambda i: {j for edge in edges if i in edge for j in edge if j != i}


def conn(X):
    left = set(X)
    while left:
        v = {min(left)}
        while new := set().union(*(nb(j) for j in v)) & (left - v):
            v |= new
        left -= v
        yield v


def mixed(S):
    # Count the distinct simple lowerings and all their inactive reflections.
    roots = set()
    seed = [tuple(int(i == j) for j in sorted(nodes)) for i in S]
    while seed:
        u = seed.pop()
        if u in roots:
            continue
        roots.add(u)
        for j in nodes - S:
            v = list(u)
            v[int(j) - 1] = -v[int(j) - 1] + sum(u[int(k) - 1] for k in nb(j))
            seed.append(tuple(v))
    return len(roots) > 7


supports = [
    set(S)
    for size in range(2, 8)
    for S in combinations(sorted(nodes), size)
    if mixed(set(S))
]
assert len(supports) == 103

# Angular bounds of E7_ALL_VERTEX, each digit repeated by its multiplicity.
ANG = {
    "14": "223333",
    "15": "4",
    "23": "4",
    "24": "335",
    "25": "44",
    "34": "22",
    "35": "444",
    "45": "2",
    "46": "25555",
    "47": "255",
    "57": "6666",
    "124": "333",
    "125": "44",
    "134": "22",
    "135": "44",
    "145": "3",
    "146": "355",
    "147": "3",
    "235": "4444",
    "236": "4",
    "237": "4",
    "246": "555",
    "247": "5",
    "346": "55",
    "356": "4",
    "357": "4",
    "456": "2",
    "457": "2",
    "467": "2555",
    "1235": "444",
    "1246": "5",
    "1346": "55",
    "1456": "3",
    "1457": "3",
    "1467": "35",
    "2346": "5",
    "2356": "44",
    "2357": "44",
    "2367": "4",
    "2467": "55",
    "3467": "5",
    "3567": "4",
    "4567": "2",
    "12346": "5",
    "12356": "4",
    "12357": "4",
    "13467": "5",
    "14567": "3",
    "23567": "44",
    "123567": "4",
}
assert set(ANG) <= set(map(srt, supports))


def adjacent(i, j):
    return int(j in nb(i))


U = (2, 2, 3, 4, 3, 2, 1)
V = (4, 7, 8, 12, 9, 6, 3)
W = (2, 3, 4, 6, 5, 4, 3)


@lru_cache(None)
def forest(A, T):
    # Costs by greedy propagation. Return each possible list of
    # omitted path starts except the most expensive one.
    outside = nodes - set(T)
    rows = set()
    for seq in permutations(sorted(outside)):
        # Put all active sources into the queue, including the retained part.
        cost = {j: 3**k for k, j in enumerate(seq)}
        reached = {j: (0, ()) for j in T}
        while outside - reached.keys():
            c, j, p = min(
                (cost[j] + d, j, p + (j,))
                for j in outside - reached.keys()
                for d, p in (
                    [(0, ())] if j in A else [reached[k] for k in nb(j) if k in reached]
                )
            )
            reached[j] = c, p
        row = []
        for _, p in sorted(reached[j] for j in outside)[:-1]:
            b = p[0]
            row.append((b in A, srt(nb(b) & set(T))))
        rows.add(tuple(sorted(row)))
    return rows


def caps(A, i, v):
    if i not in A:
        return ANG.get(A, "").count(i)
    return min(
        sum(v + int(bool(j)) if flag else 1 - v for flag, j in row)
        for row in forest(A, i)
    )


def extra(A, i):
    # i active, neighbors all active, some adjacent active carries a true leaf.
    return (
        i in A
        and nb(i) <= set(A)
        and any(min(nb(k)) in nb(i) and len(nb(k)) == 1 for k in nodes - set(A))
    )


def labels(A, i):
    if i not in A:
        return [(0, b, b) for b in range(caps(A, i, 0) + 1)]
    rows = forest(A, i)
    maxk = min(sum(active for active, _ in row) for row in rows)
    out = set()
    for d in range(1, 13):
        h = caps(A, i, d % 2)
        trip = maxk if extra(A, i) and (d + 1) % 3 == 0 else 0
        quad = maxk if extra(A, i) and (d + 1) % 4 == 0 else 0
        for s, a, b in product(range(h + 1), range(trip + 1), range(quad + 1)):
            out.add((d, s + 2 * a + 2 * b, s + a))
    return sorted(out)


def limits(A):
    tables = {i: labels(A, i) for i in "1234567"}
    upper = [max(x - d for d, x, g in tables[i]) for i in "1234567"]
    choices = {}
    for k, i in enumerate("1234567"):
        b = min((sum(x * y for x, y in zip(upper, w)) - 1) // w[k] for w in (U, V, W))
        pts = set()
        for d0, x, g in tables[i]:
            for d in range(d0, d0 + b + 1, 12) if i in A else (0,):
                if d - x + upper[k] <= b:
                    pts.add((d, x, g))
        choices[i] = sorted(pts)
    return choices


from sage.all import ZZ, GF, PolynomialRing, matrix, vector

K = GF(65521)
O = PolynomialRing(K, "x")
const = (K(179), K(307), K(419), K(562), K(811))


@lru_cache(None)
def data(T):
    s = len(T)
    c = matrix(ZZ, [[2 * (a == b) - adjacent(a, b) for b in T] for a in T])
    # Longest word by walking strictly down from rho. Verify opposition.
    W = matrix.identity(ZZ, s)
    steps = []
    while any(v > 0 for v in W * vector(ZZ, [1] * s)):
        j = next(l for l, v in enumerate(W * vector(ZZ, [1] * s)) if v > 0)
        W = W - c.column(j).column() * W.row(j).row()
        steps.append(j)
    assert W**2 == 1 and all(sum(r) == -1 and min(r) == -1 for r in W.rows())
    return c, steps, (-W).change_ring(ZZ), c.inverse() * (1 - W)


@lru_cache(60)
def character(T, d):
    s = len(T)
    c, steps, _, _ = data(T)
    N = [[j for j in range(s) if c[i, j] < 0] for i in range(s)]
    # Demazure strings in lowering coefficients, signed when the
    # current pairing is negative. No truncation or normalization.
    R = {(0,) * s: 1}
    for j in steps:
        L = defaultdict(int)
        for b, m in R.items():
            k = d[j] - 2 * b[j] + sum(b[l] for l in N[j])
            for a in range(min(0, k + 1), max(0, k + 1)):
                L[b[:j] + (b[j] + a,) + b[j + 1 :]] += m if k >= 0 else -m
        R = {b: m for b, m in L.items() if m}
    assert min(R.values()) == 1 and all(min(b) >= 0 for b in R)
    width = tuple(data(T)[3] * vector(ZZ, d))
    assert R[width] == 1
    return R


@lru_cache(4000)
def line(T, d, full=False):
    weights = character(T, d)
    N = 1 + max(sum(u) for u in weights)
    m = (len(T) + 1) if full else 1
    a = [[[0] * N for _ in range(i + 1)] for i in range(m)]
    for u, c in weights.items():
        w = (int(c) * prod(pow(int(x), b, 65521) for x, b in zip(const, u))) % 65521
        j = sum(u)
        v = (1,) + u
        for t in range(m):
            for r in range(t + 1):
                a[t][r][j] += w * (v[r] * v[t])
    if full:
        R = matrix(
            O, [[O(a[max(r, t)][min(r, t)]) for t in range(m)] for r in range(m)]
        )
        return R.det()
    return O(a[0][0])


@lru_cache(350)
def possibilities(T, d, rows):
    # Drop Laurent orders at the origin. Use gcds of entire products.
    s = len(T)
    g = line(T, d, True)
    h = O(0)
    for row in rows:
        term = g
        for active, j in row:
            b = line(T, d)
            if j:
                v = tuple(int(k == j) for k in T)
                b *= line(T, v)
                if not active:
                    b -= line(T, tuple(k + l for k, l in zip(d, v)))
            term *= b
        if term:
            h = h.gcd(term)
    if not h:
        return None
    sides = [{(0, 1, 0, 0)}, {(0, 1, 0, 0)}]
    for f, n in sorted(h.factor(), key=lambda pair: (-pair[1], -pair[0].degree())):
        if not f[0]:
            continue
        de = int(f.degree())
        hi = int(f[de] / f[0])
        lo = int(f[1] / f[0])
        bk = int(f[de - 1] / f[de])
        L = min(sides, key=len)
        for _ in range(n):
            L |= {
                (a + de, b * hi % 65521, (c + lo) % 65521, (e + bk) % 65521)
                for a, b, c, e in L
            }
            if len(L) > 20000:
                return None
    small, big = sorted(sides, key=len)
    return [(a, pow(b, -1, 65521), c, e) for a, b, c, e in small], big


@lru_cache(5000)
def signature(T, l, a):
    c, _, star, width = data(T)
    h = vector(ZZ, l)
    v = vector(ZZ, width * h)
    h = vector(ZZ, a)
    return (
        int(sum(v)),
        int(prod(x**k for x, k in zip(const, v))),
        int(sum(x * k for x, k in zip(const, h))),
        int(sum(k / x for x, k in zip(const, star * h))),
    )


@lru_cache(200000)
def passes(A, T, d, l, a):
    if not any(l) or not any(d):
        return True
    if len(T) >= 4 and sum(d) > 15:
        return True
    opts = possibilities(T, d, tuple(sorted(forest(A, T))))
    if opts is None:
        return True
    n, h, u, v = signature(T, l, a)
    small, big = opts
    return any(
        (n - j, h * z % 65521, (u - p) % 65521, (v - q) % 65521) in big
        for j, z, p, q in small
        if j <= n
    )


def test(A):
    opts = limits(A)
    if not all(opts.values()):
        return [0] * 8
    cells = [
        "".join(b)
        for j in (2, 3, 4, 5)
        for b in combinations("1234567", j)
        if len(list(conn(b))) == 1 and set(A) & set(b)
    ]
    # Inactive nodes first, then the nodes touching most retained positions.
    order = srt(nodes - set(A))
    while len(order) < 7:
        order += min(
            nodes - set(order),
            key=lambda j: (-len(nb(j) & set(order)), len(opts[j]), j),
        )
    check = [
        [
            T
            for T in cells
            if (len(T) == 5 and i == 6)
            or (len(T) < 5 and order[i] in T and set(T) <= set(order[: i + 1]))
        ]
        for i in range(7)
    ]
    vals = {}
    stats = [0] * 8
    directions = [dict(zip("1234567", v)) for v in (U, V, W)]

    def go(k):
        stats[k] += 1
        assert k != 7, (A, vals)
        j = order[k]
        for d, h, l in opts[j]:
            vals[j] = (d, h, l)
            if all(
                sum(r[j] * (h - d) for j, (d, h, l) in vals.items())
                + sum(r[j] * max(e - c for c, e, l in opts[j]) for j in order[k + 1 :])
                > 0
                for r in directions
            ) and all(
                passes(A, T, *map(tuple, zip(*(vals[i] for i in T)))) for T in check[k]
            ):
                go(k + 1)
            del vals[j]

    go(0)
    return stats


if __name__ == "__main__":
    import sys

    total = [0] * 8
    for a in sys.argv[1:] or sorted(map(srt, supports), key=lambda v: (len(v), v)):
        stats = test(a)
        print(a, stats, flush=True)
        total = [x + y for x, y in zip(stats, total)]
    print("PASS", total, line.cache_info(), possibilities.cache_info())
