"""E8 first-layer residual irreducibility. Run with sage -python.

Derive angular factors from the diagram. Compute exact vertices
by inclusive path orders. Exclude nonzero summands by integral
edge assignments and exposed polynomials.
"""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, prod

V = set(range(1, 9))
E = "13 34 24 45 56 67 78".split()
G = {i: set() for i in V}
for row in E:
    i, j = map(int, row)
    G[i].add(j)
    G[j].add(i)


def name(S):
    return "".join(map(str, sorted(S)))


def blocks(S):
    left = V - set(S)
    while left:
        A = {min(left)}
        while True:
            B = (A | set.union(*(G[i] for i in A))) & left
            if A == B:
                break
            A = B
        left -= A
        yield A


def simple(S):
    for A in blocks(S):
        edges = [j for i in S for j in G[i] & A]
        if (
            len(edges) != 1
            or len(G[edges[0]] & A) > 1
            or any(len(G[i] & A) > 2 for i in A)
        ):
            return False
    return all(len(G[i] - set(S)) <= 1 for i in S)


def graph(S):
    def parents(A):
        return set(S) & set.union(*(G[i] for i in A))

    counts = {}
    shared = None
    parts = list(blocks(S))
    for B in parts:
        for j in B:
            I = G[j] & set(S)
            if not I:
                continue
            k = sum(len(A) for A in parts if A != B and parents(A) <= I)
            a = len(I) + k - 2
            if a > 0:
                counts[j] = a
            if len(I) >= 2 and parents(B) == I and len(B) > 1:
                assert shared is None and len(I) == 2
                shared = name(I), len(B) - 1
    return counts, shared


def mixed():
    for n in range(2, 9):
        for S in combinations(sorted(V), n):
            if not simple(S):
                yield S


def forest_hull(S, counts, shared):
    """Explore admissible parent orders, then reflect in inactive walls."""

    def admissible(parent):
        left = {i: set() for i in V}
        for i, p in parent.items():
            for j in {i} | (G[i] - {p}):
                left[j].add(p)
        done = []
        while True:
            more = sorted(i for i in V - set(done) if left[i] <= set(done))
            if not more:
                break
            done.extend(more)
        return done, V - set.union(*left.values())

    inactive = sorted(V - set(S))
    corr = {j: counts.get(j, 0) for j in inactive}
    if shared:
        pair, e = shared
        b = 4
        corr[b] -= e
    out = set()
    for near in product(*(sorted(G[i]) for i in inactive)):
        parent = dict(zip(inactive, near))
        order, tips = admissible(parent)
        if len(order) < 8:
            continue
        paths = {}
        for i in order:
            paths[i] = [i] + (paths[parent[i]] if i in parent else [])
        for j in tips:
            v = [0] * 8
            for i in V - {j}:
                for k in paths[i]:
                    v[k - 1] += 1
            if shared:
                v[paths[b][-1] - 1] -= e
            out.add(tuple(v))
    queue = list(out)
    for v in queue:
        for j in inactive:
            a = list(v)
            a[j - 1] = sum(v[k - 1] for k in G[j]) - v[j - 1] - corr[j]
            if tuple(a) not in out:
                out.add(tuple(a))
                queue.append(tuple(a))
    return sorted(out)


def swaps(S, counts, shared):
    """Generate edges from adjacent distance swaps and chamber walls."""
    inactive = sorted(V - set(S))
    corr = {j: counts.get(j, 0) for j in inactive}
    if shared:
        pair, e = shared
        corr[4] -= e
    placed = {}

    def add(order, left, paths):
        if not left:
            total = [0] * 8
            for j in order[:-1]:
                for i in paths[j]:
                    total[i - 1] += 1
            if shared:
                total[paths[4][-1] - 1] -= e
            placed[order] = tuple(total)
            return
        for i in left:
            if i in S:
                prev = ()
            else:
                p = next((j for j in order if j in G[i]), None)
                if p is None:
                    continue
                prev = paths[p]
            paths[i] = (i,) + prev
            add(order + (i,), left - {i}, paths)
            del paths[i]

    def reflect(v, i):
        m = sum(v[k - 1] for k in G[i]) - v[i - 1] - corr[i]
        return v[: i - 1] + (m,) + v[i:]

    add((), V, {})
    edges = set()
    for p, v in placed.items():
        for k, (a, b) in enumerate(zip(p, p[1:])):
            q = p[:k] + (b, a) + p[k + 2 :]
            if q in placed:
                w = placed[q]
            else:
                assert b in inactive and a in G[b] and not (G[b] & set(p[:k]))
                w = reflect(v, b)
            if v != w:
                edges.add(tuple(sorted((v, w))))
    points = set(placed.values())
    todo = list(points)
    for v in todo:
        for i in inactive:
            w = reflect(v, i)
            if w not in points:
                points.add(w)
                todo.append(w)
    ordered = sorted(points)
    idx = {v: i for i, v in enumerate(ordered)}
    perms = [[idx[reflect(v, i)] for v in ordered] for i in inactive]
    edges = {(idx[v], idx[w]) for v, w in edges}
    todo = list(edges)
    for a, b in todo:
        for p in perms:
            i, j = p[a], p[b]
            h = (i, j) if i < j else (j, i)
            if h not in edges:
                edges.add(h)
                todo.append(h)
    adj = [set() for _ in ordered]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    return ordered, adj


def delta(a, b):
    return tuple(x - y for x, y in zip(a, b))


def step(a, b):
    d = delta(a, b)
    g = gcd(*d)
    return g, tuple(z // g for z in d)


def placements(v, adj):
    """Anchor a primitive edge and propagate all integer step choices."""
    order = sorted(range(len(v)), key=lambda i: -len(adj[i]))
    a, b = next(
        (i, j)
        for i in order
        for j in sorted(adj[i], key=lambda j: -len(adj[j]))
        if gcd(*delta(v[j], v[i])) == 1
    )
    zero = (0,) * 8
    out = []

    def options(h, i):
        links = adj[i] & h.keys()
        if not links:
            return None
        j = min(links)
        d, t = step(v[i], v[j])
        choices = [tuple(x + k * y for x, y in zip(h[j], t)) for k in range(d + 1)]
        for l in links - {j}:
            w = delta(v[i], v[l])
            q = next(k for k, x in enumerate(w) if x)

            def good(z):
                if z == h[l]:
                    return True
                c = z[q] - h[l][q]
                f = w[q]
                return (
                    c * f > 0
                    and abs(c) <= abs(f)
                    and all((a - b) * f == c * y for a, b, y in zip(z, h[l], w))
                )

            choices = [z for z in choices if good(z)]
        return choices

    def search(h, pool):
        while pool:
            i = pool.pop()
            links = adj[i] & h.keys()
            if len(links) < 2:
                continue
            j = next(iter(links))
            if all(h[k] == h[j] for k in links):
                # Three distinct vertices cannot be collinear.
                h[i] = h[j]
            else:
                opts = options(h, i)
                if not opts:
                    return
                if len(opts) != 1:
                    continue
                h[i] = opts[0]
            pool.update(adj[i] - h.keys())
        if len(h) == len(v):
            if any(x != zero for x in h.values()):
                out.append([h[k] for k in range(len(v))])
            return
        best = None
        for i in order:
            if i in h:
                continue
            opts = options(h, i)
            if opts is not None and (best is None or len(opts) < len(best[1])):
                best = i, opts
                if len(opts) <= 2:
                    break
        assert best is not None
        i, opts = best
        for z in opts:
            search({**h, i: z}, adj[i] - h.keys())

    search({a: zero, b: zero}, (adj[a] | adj[b]) - {a, b})
    return out


def angles(S, U):
    """Angular character support and shared sums, with multiplicities."""
    counts, shared = graph(S)
    G1 = {i: [tuple(1 if j == i else 0 for j in range(1, 9))] for i in S}
    factors = []
    for B in blocks(S):
        for b in B:
            I = set(S) & G[b]
            chars = []
            for i in I:
                char = sorted(
                    tuple(r[j - 1] if j in B else 0 for j in range(1, 9))
                    for r in U
                    if r[i - 1] and all(not r[j - 1] for j in V - B - {i})
                )
                chars.append(char)
                G1[i] = [
                    tuple(a + c for a, c in zip(u, v)) for u in G1[i] for v in char
                ]
            if counts.get(b):
                assert chars and all(c == chars[0] for c in chars)
                factors.append((chars[0], counts[b]))
            if shared and b == 4:
                pair, e = shared
                assert name(I) == pair and e == len(B) - 1
                h = [
                    r
                    for r in U
                    if any(r[i - 1] for i in I) and all(not r[j - 1] for j in B)
                ]
                factors.append((h, e))
    assert sorted(U) == sorted(sum(G1.values(), []))
    return factors


def roots():
    """Generate the E8 roots by closure under simple reflections."""
    todo = [tuple(int(i == j) for i in range(1, 9)) for j in range(1, 9)]
    known = set(todo)
    for v in todo:
        for i in V:
            u = list(v)
            u[i - 1] = sum(v[j - 1] for j in G[i]) - v[i - 1]
            if tuple(u) not in known:
                todo.append(tuple(u))
                known.add(tuple(u))
    assert len(known) == 240
    plus = [r for r in todo if min(r) >= 0]
    assert len(plus) == 120
    return plus


# Support, deleted letter, varying letter, prime. Every test
# filters the surviving integral edge assignments.
WITNESSES = defaultdict(list)
for _row in """
12 1 3 521
12 1 3 541
13 1 2 521
13 1 2 541
15 1 4 523
16 1 3 503
26 6 1 509
26 1 2 509
27 7 3 503
28 8 1 541
36 1 3 523
56 5 1 503
57 5 1 503
58 5 1 503
67 6 1 523
68 6 1 523
78 7 1 521
136 1 3 523
156 1 2 503
157 7 1 509
158 1 2 503
167 1 2 521
168 1 3 503
267 6 1 509
268 6 1 509
278 7 1 503
367 6 4 509
368 6 4 509
567 5 1 503
568 5 1 503
578 5 1 503
678 6 1 523
1367 1 2 509
1368 1 3 523
1567 1 2 503
1568 1 2 503
1578 7 1 509
1678 1 2 521
2678 6 1 509
3678 6 4 509
5678 5 1 503
13678 1 2 509
15678 1 2 503
""".splitlines():
    if _row:
        _key, _i, _k, _p = _row.split()
        WITNESSES[_key].append((int(_i) - 1, int(_k) - 1, int(_p)))


def check_angles(S, factors):
    from sage.all import PolynomialRing, QQ

    A = PolynomialRing(QQ, "x", 8)
    checked = []
    for terms, e in factors:
        f = A({r: 1 for r in terms})
        assert e > 0 and len(f.variables()) <= 6
        assert all(f.gcd(g).is_unit() for g in checked)
        # A variable of degree one with relatively prime coefficients.
        assert any(
            f.degree(x) == 1 and f.gcd(f.derivative(x)).is_unit() for x in f.variables()
        )
        checked.append(f)
    counts, shared = graph(S)
    for j in V - set(S):
        x = A.gen(j - 1)
        value = prod(
            f.subs({y: 0 for y in A.gens() if y != x}) ** e
            for f, (terms, e) in zip(checked, factors)
            if not any(sum(r[i - 1] for i in S) for r in terms)
        )
        assert value == (1 + x) ** counts.get(j, 0)


def spread(points, face, k):
    low = min(points[i][k] for i in face)
    return max(points[i][k] for i in face) - low


def modular(S, U, factors, i, k, p, m, width):
    """Specialize a bordered Hessian modulo p. Keep minimum x_i only."""
    from sage.all import GF, PolynomialRing, ZZ, matrix, vector

    C = matrix(
        ZZ,
        [[2 * int(a == b) - int(a in G[b]) for a in range(1, 9)] for b in range(1, 9)],
    )
    M = C.inverse()
    assert M.denominator() == 1 and min(M.list()) > 0
    lam = M * vector(ZZ, [int(j in S) for j in range(1, 9)])
    assert i != k
    R = GF(p)
    A = PolynomialRing(R, "t")
    B = PolynomialRing(R, ["t", "s"])
    t, s = B.gens()
    z = list(map(B, (2, 3, 5, 7, 11, 13, 17, 19)))
    z[k] *= t
    z[i] *= s

    def value(r):
        return prod(a**b for a, b in zip(z, r) if b)

    H = matrix(B, 9, 9)
    for j, b in enumerate(lam):
        H[j, 8] = H[8, j] = b
    for r in U:
        w = vector(R, (*r, 0))
        H += w.column() * w.row() * value(r)
    f = -H.det()
    a = A({x: c for (x, y), c in f.dict().items() if y == m})
    assert a and min(y for (x, y) in f.dict()) == m
    den = B(prod(sum(value(r) for r in terms if not r[i]) ** e for terms, e in factors))
    assert den and not den.degree(s)
    d = A({x: c for (x, y), c in den.dict().items()})
    q, rem = a.quo_rem(d)
    assert not rem
    q = q.shift(-q.valuation())
    assert q.degree() == width
    choices = {0}
    dec = q.factor()
    assert dec.value() == q
    for g, e in dec:
        choices = {j + g.degree() * a for j in choices for a in range(e + 1)}
    return choices


def exclude(S, v, U, factors, cand):
    key = name(S)
    assert bool(cand) == (key in WITNESSES)
    for i, k, p in WITNESSES.get(key, []):
        m = min(a[i] for a in v)
        assert m == sum(len(B) for B in blocks({i + 1}) if not (B & set(S)))
        face = [j for j, a in enumerate(v) if a[i] == m]
        w = spread(v, face, k)
        choices = modular(S, U, factors, i, k, p, m, w)
        old = len(cand)
        cand = [a for a in cand if spread(a, face, k) in choices]
        assert len(cand) < old
        print(
            "exclude",
            key,
            i + 1,
            k + 1,
            p,
            w,
            sorted(choices),
            old - len(cand),
            flush=True,
        )
    assert not cand


def main():
    from sage.all import matrix, ZZ

    stats = Counter()
    pos = roots()
    seen = set()
    for S in mixed():
        counts, shared = graph(S)
        U = [r for r in pos if sum(r[i - 1] for i in S) == 1]
        assert len(U) > 8
        factors = angles(S, U)
        check_angles(S, factors)
        v, adj = swaps(S, counts, shared)
        # Exact affine dimension and independent parent-order reconstruction.
        assert matrix(ZZ, [delta(a, v[0]) for a in v[1:]]).rank() == 7
        assert forest_hull(S, counts, shared) == v
        cand = placements(v, adj)
        print(
            name(S),
            counts,
            shared,
            len(v),
            sum(map(len, adj)) // 2,
            len(cand),
            flush=True,
        )
        stats["mixed"] += 1
        stats["angular"] += bool(counts)
        stats["shared"] += bool(shared)
        stats["flexible"] += bool(cand)
        stats["placements"] += len(cand)
        stats["vertices"] += len(v)
        stats["edges"] += sum(map(len, adj)) // 2
        if cand:
            seen.add(name(S))
        exclude(S, v, U, factors, cand)
    assert seen == set(WITNESSES)
    assert stats["mixed"] == 225 and stats["angular"] == 109
    assert stats["shared"] == 26 and stats["flexible"] == 40
    assert stats["placements"] == 49
    print("PASS E8 mixed vertices", dict(stats))


if __name__ == "__main__":
    main()
