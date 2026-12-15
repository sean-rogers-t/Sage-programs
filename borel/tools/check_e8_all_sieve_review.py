"""Second E8 width proof. Run with sage -python.

No imports from the primary calculation. Uses tangent orbits, closed
edge bounds, whole products and four invariants of their divisors.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import prod
from sage.all import GF, PolynomialRing, ZZ, matrix, vector

nodes = "12345678"
edges = ("13", "24", "34", "45", "56", "67", "78")
adj = {u: {v for e in edges if u in e for v in e if v != u} for u in nodes}


@lru_cache(None)
def branch(u, prev):
    return frozenset({u}.union(*(branch(v, u) for v in adj[u] - {prev})))


@lru_cache(None)
def path(u, v):
    if u == v:
        return (u,)
    i, = [i for i in adj[u] if v in branch(i, u)]
    return (u,) + path(i, v)


def mixed(A):
    # All inactive translates of the active simple roots.
    orbit = set()
    todo = [tuple(int(i == j) for j in nodes) for i in A]
    while todo:
        b = todo.pop()
        if b in orbit:
            continue
        orbit.add(b)
        for j in set(nodes) - set(A):
            i = nodes.index(j)
            c = sum(b[nodes.index(k)] for k in adj[j]) - b[i]
            todo.append(b[:i] + (c,) + b[i + 1:])
    assert len(orbit) >= 8
    return len(orbit) > 8


supports = [
    "".join(A) for n in range(2, 9)
    for A in combinations(nodes, n) if mixed(A)
]
assert len(supports) == 225


def ceiling(A, i):
    # Forced vertices in each rooted branch attached at i.
    active = set(A)
    P = adj[i] & active
    h = {
        j: 1 + sum(len(B) for k in adj[j] - {i}
                   for B in [branch(k, j)] if not B & active)
        for j in adj[i]
    }
    total = sum(h[j] for j in P)
    if i not in A:
        if not P:
            total = min(h[j] for j in adj[i] if branch(j, i) & active)
        return (max(0, total - 2),)

    def inactive(j, p):
        return 0 if j in A else 1 + sum(inactive(k, j) for k in adj[j] - {p})

    odd = 6 + total - sum(inactive(j, i) for j in adj[i]) - int(bool(P))
    return sum(h.values()) - 1, odd


def cartan(T):
    return matrix(ZZ, [[2 * (i == j) - (i in adj[j]) for j in T] for i in T])


INV = cartan(nodes).inverse()
tests = [{j: int(INV[nodes.index(i), nodes.index(j)]) for j in nodes} for i in nodes if len(adj[i]) == 1]
assert len(tests) == 3


def limits(A):
    # For fixed parity and edge length, each +2 in the label costs
    # exactly twice the corresponding coefficient in every inequality.
    smallest = {}
    for i in nodes:
        b = ceiling(A, i)
        smallest[i] = [
            (d, k) for d in ((1, 2) if i in A else (0,))
            for k in range(b[d % 2] + 1)
        ]
    gain = {i: max(k - d for d, k in smallest[i]) for i in nodes}
    choices = {}
    for i in nodes:
        rest = [sum(w[j] * gain[j] for j in nodes if j != i) for w in tests]
        values = []
        for d, k in smallest[i]:
            while all(a + w[i] * (k - d) > 0 for a, w in zip(rest, tests)):
                values.append((d, k))
                if i not in A:
                    break
                d += 2
        choices[i] = sorted(values)
    return choices


@lru_cache(None)
def layers(A, T):
    # Use every assignment of distinct powers of three to the complement.
    outside = sorted(set(nodes) - set(T))
    candidates = {
        j: {tuple(k for k in path(i, j) if k not in T) for i in A}
        for j in outside
    }
    rows = set()
    for perm in permutations(outside):
        costs = {i: 3**j for j, i in enumerate(perm)}
        routes = [
            min((sum(costs[x] for x in q), q) for q in candidates[j])
            for j in outside
        ]
        assert len(set(c for c, q in routes)) == len(routes)
        row = []
        for _, q in sorted(routes)[:-1]:
            b = q[0]
            meet = adj[b] & set(T)
            assert len(meet) <= 1 and (b in A or meet)
            assert all(j not in A and adj[j].isdisjoint(T) for j in q[1:])
            row.append((b in A, "".join(meet)))
        rows.add(tuple(sorted(row)))
    return tuple(sorted(rows))


p = 65521
F = GF(p)
O = PolynomialRing(F, "t")
constant = (179, 307, 419, 562, 811, 1013)


@lru_cache(None)
def rootdata(T):
    # Reflect rho toward the antidominant chamber, recording a reduced
    # word and the positive roots crossed in reverse.
    s = len(T)
    C = cartan(T)
    W = matrix.identity(ZZ, s)
    rho = vector(ZZ, [1] * s)
    steps = []
    roots = []
    while max(W * rho) > 0:
        j = next(i for i, x in enumerate(W * rho) if x > 0)
        root = tuple(map(int, W.row(j)))
        assert min(root) >= 0
        roots.append(root)
        W -= C.column(j).column() * W.row(j).row()
        steps.append(j)
    assert len(set(roots)) == len(roots)
    assert W**2 == 1 and all(list(row).count(-1) == 1 and list(row).count(0) == s-1 for row in W)
    star = tuple(list(row).index(-1) for row in W)
    width = C.inverse() * (1 - W)
    assert all(x in ZZ for x in width.list())
    factors = []
    for root in roots:
        coeff = F(prod(pow(c, e, p) for c, e in zip(constant, root)))
        factors.append((root, O(coeff).shift(sum(root))))
    return tuple(steps), star, width.change_ring(ZZ), factors, prod(1 - z for b, z in factors)


@lru_cache(12000)
def signature(T, v):
    _, star, width, _, _ = rootdata(T)
    b = tuple(map(int, width * vector(ZZ, v)))
    return (
        sum(b),
        prod(pow(c, a, p) for c, a in zip(constant, b)) % p,
        sum(c * a for c, a in zip(constant, v)) % p,
        sum(v[star[i]] * pow(constant[i], -1, p) for i in range(len(T))) % p,
    )


@lru_cache(None)
def neighbors(T):
    return [[T.index(j) for j in adj[i] if j in T] for i in T]


def demazure(T, d):
    # Signed string expansion in the normalized deficit coordinates.
    s = len(T)
    w = {(0,) * s: 1}
    nb = neighbors(T)
    for i in rootdata(T)[0]:
        a = defaultdict(int)
        for b, m in w.items():
            k = d[i] - 2 * b[i] + sum(b[j] for j in nb[i])
            for x in range(min(0, k + 1), max(0, k + 1)):
                a[b[:i] + (b[i] + x,) + b[i + 1:]] += m if k >= 0 else -m
        w = {b: m for b, m in a.items() if m}
    assert min(w.values()) == 1 and all(min(b) >= 0 for b in w)
    return w


def signed_orbit(T, d):
    # The deficit of a translate of lambda+rho determines both its
    # translated labels and the next possible simple descents.
    s = len(T)
    nb = neighbors(T)
    todo = [((0,) * s, 1)]
    w = {}
    while todo:
        b, m = todo.pop()
        if b in w:
            assert w[b] == m
            continue
        w[b] = m
        for i in range(s):
            k = d[i] + 1 - 2 * b[i] + sum(b[j] for j in nb[i])
            if k > 0:
                todo.append((b[:i] + (b[i] + k,) + b[i + 1:], -m))
    return w


def moments(T, w, full):
    # Use all ordered entries of the moment matrix before specialization.
    h = 1 + max(sum(b) for b in w)
    m = (1 + len(T)) if full else 1
    rows = [[[0] * h for _ in range(i + 1)] for i in range(m)]
    for b, n in w.items():
        val = n * prod(pow(c, k, p) for c, k in zip(constant, b)) % p
        j = sum(b)
        u = (1,) + b
        for i in range(m):
            for k in range(i + 1):
                rows[i][k][j] += val * u[i] * u[k]
    return matrix(O, m, m, lambda i, j: O(rows[max(i,j)][min(i,j)]))


def exact(product, base):
    q, r = product.quo_rem(base)
    assert not r
    return q


def direct(T, d, full):
    M = moments(T, demazure(T, d), full)
    return M[0, 0], (M.det() if full else None)


def logarithmic(T, d, full):
    # M = f^2 D^2 log f via the numerator moments and individual roots.
    _, _, _, factors, den = rootdata(T)
    jet = moments(T, signed_orbit(T, d), full)
    num = jet[0, 0]
    f = exact(num, den)
    if not full:
        return f, None
    s = len(T)
    correction = [(b, z * exact(num, 1 - z)**2) for b, z in factors]
    def value(i, j):
        M = num * jet[i + 1, j + 1] - jet[0, i + 1] * jet[0, j + 1]
        M += sum(b[i] * b[j] * q for b, q in correction if b[i] and b[j])
        return exact(M, den**2)
    H = matrix(O, s, s, value)
    return f, exact(H.det(), f**(s - 1))


@lru_cache(12000)
def line(T, d, full=False):
    s = len(T)
    if s == 2 or sum(d) <= (13 if s == 3 else 5 if s == 4 else 2):
        pair = direct(T, d, full)
    else:
        pair = logarithmic(T, d, full)
    assert pair[0].degree() == signature(T, d)[0] and pair[0][0] == 1
    return pair


@lru_cache(2500)
def dividing(T, d, rows):
    f, G = line(T, d, True)
    if not G:
        return None
    gcd = O.zero()
    for row in rows:
        h = G
        for active, i in row:
            layer = f
            if i:
                tail = tuple(int(j == i) for j in T)
                layer *= line(T, tail)[0]
                if not active:
                    raised = tuple(x + y for x, y in zip(d, tail))
                    layer -= line(T, raised)[0]
            h *= layer
        if h:
            gcd = gcd.gcd(h)
    if not gcd:
        return None
    # Strip t. Split the prime powers so each side supplies a possible
    # signature. No assignment of a divisor to a specific layer.
    halves = [{(0, 1, 0, 0)}, {(0, 1, 0, 0)}]
    for g, e in sorted(gcd.factor(), key=lambda q: (-q[1], -q[0].degree())):
        if not g[0]:
            continue
        n = int(g.degree())
        top = int(g[n] / g[0])
        low = int(g[1] / g[0])
        high = int(g[n - 1] / g[n])
        S = min(halves, key=len)
        for _ in range(e):
            S |= {
                (a + n, b * top % p, (c + low) % p, (h + high) % p)
                for a, b, c, h in S
            }
            if len(S) > 30000:
                return None
    first, second = sorted(halves, key=len)
    return [(a, pow(b, -1, p), c, h) for a, b, c, h in first], second


@lru_cache(500000)
def passes(A, T, d, v):
    if not any(v):
        return True
    parts = dividing(T, d, layers(A, T))
    if parts is None:
        return True
    n, h, x, y = signature(T, v)
    first, second = parts
    return any(
        (n - a, h * u % p, (x - b) % p, (y - c) % p) in second
        for a, u, b, c in first if n >= a
    )


cells = [
    "".join(T) for s in range(2, 7) for T in combinations(nodes, s)
    if all(set(path(T[0], i)) <= set(T) for i in T) and "".join(T) != "123456"
]


def run(A):
    stats = [0] * 9
    hits = [0] * 7
    options = limits(A)
    if not all(options.values()):
        return stats, hits
    # Assign inactive positions first. Start the active part near the
    # boundary, preferring nodes already attached to the chosen set.
    order = "".join(sorted(set(nodes) - set(A)))
    while len(order) < len(nodes):
        def key(i):
            return -len(adj[i] & set(order)), min(len(path(i, b)) for b in nodes if b not in A), len(options[i]), i
        order += min(set(A) - set(order), key=key)
    look = [
        [T for T in cells if set(A) & set(T) and order[k] in T and set(T) <= set(order[:k+1])]
        for k in range(8)
    ]
    values = {}
    gains = {i: max(k - d for d, k in options[i]) for i in nodes}

    def visit(z):
        stats[z] += 1
        assert z < 8, (A, values)
        i = order[z]
        for d, k in options[i]:
            values[i] = d, k
            if all(
                sum(w[b] * (v - e) for b, (e, v) in values.items())
                + sum(w[b] * gains[b] for b in order[z+1:]) > 0
                for w in tests
            ):
                for T in look[z]:
                    if not passes(A, T, *map(tuple, zip(*(values[b] for b in T)))):
                        hits[len(T)] += 1
                        break
                else:
                    visit(z + 1)
            del values[i]

    visit(0)
    return stats, hits


def controls():
    # Compare the two reconstructions on each connected shape.
    sample = ["13", "134", "2345", "1345", "12345", "13456", "234567", "134567"]
    for T in sample:
        for j in (0, 1):
            d = tuple(int(k == j) for k in range(len(T)))
            assert direct(T, d, True) == logarithmic(T, d, True)


if __name__ == "__main__":
    import sys

    controls()
    total = [0] * 9
    kills = [0] * 7
    for A in sys.argv[1:] or supports:
        assert A in supports
        stats, hits = run(A)
        total = [x + y for x, y in zip(stats, total)]
        kills = [a + b for a, b in zip(kills, hits)]
        print(A, *stats, flush=True)
    print("Prefixes by length:", *total)
    print("Rejections by rank 2 through 6:", *kills[2:])
    print("PASS", line.cache_info(), dividing.cache_info())
