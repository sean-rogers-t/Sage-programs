"""Second E7 vertex calculation, independent of the primary verifier.

Requires Sage. Build the determinant by exterior products. Derive
the angular powers from the graph. Use exact facet intersections,
tree-edge equations, and rational multivariate factors.
"""

from collections import defaultdict, Counter
from itertools import combinations, product
from math import prod, gcd
from fractions import Fraction
from sage.all import matrix, ZZ, QQ, Polyhedron, PolynomialRing

N = set(range(7))
LABELS = "13 34 24 45 56 67".split()
G = defaultdict(set)
for a, b in LABELS:
    i, j = int(a) - 1, int(b) - 1
    G[i].add(j)
    G[j].add(i)
C = [[2 if i == j else -int(j in G[i]) for j in range(7)] for i in range(7)]
V = [[int(v) for v in row] for row in (2 * matrix(ZZ, C).inverse()).rows()]
assert matrix(ZZ, C) * matrix(ZZ, V) == 2 * matrix.identity(7)
P = PolynomialRing(ZZ, "u", 7)
X = P.gens()
ROOTS = [
    r
    for r in product(*(range(b + 1) for b in (2, 2, 3, 4, 3, 2, 1)))
    if sum(c * c for c in r) - sum(r[int(i) - 1] * r[int(j) - 1] for i, j in LABELS)
    == 1
]
assert len(ROOTS) == 63


def name(S):
    return "".join(str(i + 1) for i in sorted(S))


def edges(S, U):
    # For each inactive block derive its character directly from
    # the grade-one roots on that block and one attached node.
    L = N - set(S)
    blocks = []
    while L:
        B = {L.pop()}
        while True:
            D = set.union(*(G[i] for i in B)) & L
            if not D:
                break
            B |= D
            L -= D
        blocks.append(B)

    def parents(B):
        return set(S) & set.union(*(G[i] for i in B))

    F = {i: X[i] for i in S}
    divisor = P(1)
    counts = {}
    shared = None
    for B in blocks:
        for b in B:
            I = G[b] & set(S)
            if not I:
                continue
            for i in I:
                char = P(
                    {
                        tuple(n if j in B else 0 for j, n in enumerate(r)): 1
                        for r in U
                        if r[i] and not any(r[j] for j in N - B - {i})
                    }
                )
                F[i] *= char
            k = sum(len(A) for A in blocks if A != B and parents(A) <= I)
            a = max(0, len(I) + k - 2)
            if a:
                counts[b + 1] = a
                divisor *= char**a
            if len(I) >= 2 and parents(B) == I and len(B) > 1:
                assert shared is None
                shared = name(I), len(B) - 1
                h = P(
                    {
                        r: 1
                        for r in U
                        if any(r[i] for i in I) and not any(r[j] for j in B)
                    }
                )
                divisor *= h ** (len(B) - 1)
    assert sum(F.values()) == P({r: 1 for r in U})
    return divisor, counts, shared


def pack(r):
    return sum(a << (5 * i) for i, a in enumerate(r))


def unpack(z):
    return tuple((z >> (5 * i)) & 31 for i in range(7))


def wedge(r):
    return [
        [
            (m | (1 << i), (-1) ** bin(m & ((1 << i) - 1)).count("1") * a)
            for i, a in enumerate(r)
            if a and not m & (1 << i)
        ]
        for m in range(128)
    ]


def quadratic(S, U):
    # Precompute exterior multiplication for every root. Positions
    # of a seven-bit mask are the selected basis vectors.
    W = list(map(wedge, U))
    sizes = list(map(pack, U))
    co = defaultdict(lambda: defaultdict(int))
    active = [V[i] for i in S]

    def loop(j, start, p, z):
        if j == 6:
            # Contract wedge product with the highest weight.
            n = [p.get(127 ^ (1 << i), 0) * (-1) ** i for i in range(7)]
            a = [sum(x * y for x, y in zip(n, r)) for r in active]
            for i, c in enumerate(a):
                if not c:
                    continue
                for h in range(i + 1):
                    if a[h]:
                        co[i, h][z] += c * a[h]
            return
        for k in range(start, len(U) + j - 5):
            q = defaultdict(int)
            for m, c in p.items():
                if c:
                    for t, b in W[k][m]:
                        q[t] += b * c
            if any(q.values()):
                loop(j + 1, k + 1, q, z + sizes[k])

    loop(0, 0, {0: 1}, 0)
    return {
        (i, h): P({unpack(z): c for z, c in row.items() if c})
        for (i, h), row in co.items()
        if any(row.values())
    }


def residual(S, U):
    denom, counts, shared = edges(S, U)
    rows = []
    for f in quadratic(S, U).values():
        g, r = f.quo_rem(denom)
        assert not r
        rows.append(g)
    return rows, counts, shared


def forest_hull(S, counts, shared):
    def generate(P):
        if P:
            i = next(iter(P))
            for prev in generate(P - {i}):
                for parent in G[i]:
                    yield {**prev, i: parent}
        else:
            yield {}

    def order(parent):
        # D(parent(i)) < D(j) for each inactive i and j adjacent to i,
        # j != parent(i). Add monotonicity along the chosen paths too.
        lowers = {i: set() for i in N}
        for i, j in parent.items():
            lowers[i].add(j)
            for k in G[i] - {j}:
                lowers[k].add(j)
        done = []
        while True:
            nxt = [i for i in N - set(done) if lowers[i] <= set(done)]
            if not nxt:
                break
            done += nxt
        if len(done) < 7:
            return [], []
        maxima = N - set.union(*lowers.values())
        return done, maxima

    inactive = N - set(S)
    normals = [counts.get(i + 1, 0) for i in range(7)]
    if shared is not None:
        pair, e = shared
        (b,) = G[int(pair[0]) - 1] & G[int(pair[1]) - 1]
        normals[b] -= e
    placed = set()
    for parent in generate(inactive):
        ordernodes, tips = order(parent)
        if not tips:
            continue
        paths = {}
        for i in ordernodes:
            paths[i] = [i] + (paths[parent[i]] if i in parent else [])
        for j in tips:
            v = [0] * 7
            for i in N - {j}:
                for k in paths[i]:
                    v[k] += 1
            if shared is not None:
                v[paths[b][-1]] -= e
            placed.add(tuple(v))
    # Reflect deficit exponents with the monomial shift from division.
    queue = list(placed)
    for v in queue:
        for j in inactive:
            a = list(v)
            a[j] -= sum(x * y for x, y in zip(v, C[j])) + normals[j]
            if tuple(a) not in placed:
                placed.add(tuple(a))
                queue.append(tuple(a))
                assert len(placed) < 3000
    return placed


def geometry(S, counts, shared):
    # Exact path vertices. Ask for supporting facets of their convex
    # hull and certify each edge used by the intersection of supporting
    # hyperplanes. A missing edge would only enlarge the solution set.
    V = forest_hull(S, counts, shared)
    k = S[-1]

    def proj(e):
        return e[:k] + e[k + 1 :]

    v = sorted(V)
    pts = list(map(proj, v))
    assert len(set(pts)) == len(v)
    D = Polyhedron(vertices=pts, base_ring=QQ, backend="ppl")
    assert D.dim() == 6 and not D.n_equations() and D.n_vertices() == len(v)
    inequalities = matrix(ZZ, [list(a) for a in D.inequalities()])
    pairing = matrix(ZZ, [[1, *a] for a in pts]) * inequalities.transpose()
    masks = [0] * len(v)
    faces = [0] * int(D.n_inequalities())
    for i, row in enumerate(pairing.rows()):
        assert min(row) >= 0
        for j, c in enumerate(row):
            if not c:
                masks[i] |= 1 << j
                faces[j] |= 1 << i
    adj = [set() for _ in v]
    allbits = (1 << len(v)) - 1
    for i, j in combinations(range(len(v)), 2):
        a = masks[i] & masks[j]
        if a.bit_count() < 5:
            continue
        support = allbits
        while a:
            support &= faces[(a & -a).bit_length() - 1]
            a &= a - 1
        if support == (1 << i) | (1 << j):
            adj[i].add(j)
            adj[j].add(i)
    return v, adj


def difference(v, w):
    return tuple(x - y for x, y in zip(v, w))


def candidates(v, adj):
    # Choose the most highly connected primitive-edge pair. Propagate
    # unknown fractions along a tree. Row-reduce the non-tree conditions.
    edges = [(i, j) for i, H in enumerate(adj) for j in H if i < j]

    def primitive(i, j):
        b = difference(v[i], v[j])
        return gcd(*(sum(x * y for x, y in zip(row, b)) for row in C)) == 1

    i0, j0 = max(
        ((i, j) for i, j in edges if primitive(i, j)),
        key=lambda e: len(adj[e[0]]) + len(adj[e[1]]),
    )
    queue = [i0, j0]
    parent = {j0: i0}
    path = {i0: [], j0: []}
    step = []
    for i in queue:
        for j in sorted(adj[i]):
            if j in path:
                continue
            queue.append(j)
            path[j] = path[i] + [len(step)]
            step.append(difference(v[j], v[i]))
            parent[j] = i
    assert len(queue) == len(v)

    def trim(row):
        return {j: c for j, c in row.items() if c}

    piv = {}

    def eliminate(row):
        while row:
            k = max(row)
            if k not in piv:
                c = gcd(*row.values())
                piv[k] = {j: b // c for j, b in row.items()}
                return
            a, u = piv[k][k], row[k]
            row = {j: a * b for j, b in row.items()}
            for j, b in piv[k].items():
                row[j] = row.get(j, 0) - u * b
            row = trim(row)

    for i, j in edges:
        if parent.get(i) == j or parent.get(j) == i:
            continue
        terms = {k: 1 for k in set(path[i]) - set(path[j])}
        terms.update({k: -1 for k in set(path[j]) - set(path[i])})
        b = difference(v[i], v[j])
        t = next(k for k, c in enumerate(b) if c)
        for m in range(7):
            if m != t:
                eliminate(
                    trim(
                        {
                            k: s * (step[k][m] * b[t] - step[k][t] * b[m])
                            for k, s in terms.items()
                        }
                    )
                )
    free = sorted(set(range(len(step))) - set(piv))
    bases = [gcd(*step[i]) for i in free]
    # No converse to these necessary edge constraints is used.
    placements = []
    for point in product(*(range(b + 1) for b in bases)):
        if not any(point):
            continue
        f = {j: Fraction(a, b) for j, a, b in zip(free, point, bases)}
        for j, row in sorted(piv.items()):
            f[j] = sum(
                (Fraction(-c, row[j]) * f[k] for k, c in row.items() if j != k),
                Fraction(0),
            )
        if any(not 0 <= c <= 1 or gcd(*step[j]) % c.denominator for j, c in f.items()):
            continue
        shift = {j: tuple(int(f[j] * u) for u in step[j]) for j in f}
        y = [
            tuple(sum(shift[j][k] for j in path[i]) for k in range(7))
            for i in range(len(v))
        ]

        def valid(i, j):
            d = difference(v[i], v[j])
            c = difference(y[i], y[j])
            t = next(k for k, a in enumerate(d) if a)
            return 0 <= Fraction(c[t], d[t]) <= 1 and all(
                a * c[t] == b * d[t] for a, b in zip(d, c)
            )

        if all(valid(i, j) for i, j in edges):
            placements.append(y)
    return len(free), placements


HEIGHTS = {
    "12": "2",
    "13": "1",
    "15": "5",
    "16": "6",
    "26": "2 -1",
    "27": "2",
    "36": "-1",
    "56": "5",
    "57": "5",
    "67": "6",
    "136": "36",
    "156": "15",
    "157": "15",
    "167": "16",
    "267": "226 26",
    "367": "36",
    "567": "556",
    "1367": "-1",
    "1567": "-1",
}


def widths(points):
    return tuple(int(max(a) - min(a)) for a in zip(*points))


def exposed(S, v, placements, rows):
    name0 = name(S)
    for h in HEIGHTS[name0].split():

        def cost(e):
            return (-1 if h.startswith("-") else 1) * sum(
                e[int(j) - 1] for j in h.lstrip("-")
            )

        H = max(map(cost, v))
        L = [i for i, w in enumerate(v) if cost(w) == H]

        def lead(f):
            assert max(map(cost, f.exponents())) <= H
            return P({a: b for a, b in f.dict().items() if cost(a) == H})

        forms = [lead(f) for f in rows]
        f = next(g for g in forms if g)
        assert all(g.lc() * f == f.lc() * g for g in forms if g)
        print(name0, h, "face", len(L), "terms", len(f.dict()), flush=True)
        dec = f.change_ring(QQ).factor()
        assert dec.value() == f
        possible = {(0,) * 7}
        for a, e in dec:
            w = widths(a.exponents())
            if any(w):
                print("factor", w, e, flush=True)
            possible = {
                tuple(x + j * y for x, y in zip(p, w))
                for j in range(e + 1)
                for p in possible
            }
        placements = [u for u in placements if widths([u[i] for i in L]) in possible]
        if not placements:
            return
    assert not placements


def pencil():
    # Clear prod(u_i)^2 in the common-chain pencil using w_i=1/u_i.
    for m in (3, 4, 5):
        A = PolynomialRing(ZZ, "w", m + 1)
        *w, H = A.gens()
        P = prod(1 + a * H for a in w)
        L = sum(
            (w[i] - w[j]) ** 2 * prod(1 + w[k] * H for k in range(m) if k not in (i, j))
            for i, j in combinations(range(m), 2)
        )
        z = sum(w)
        assert H * L == m * z * P - (m + H * z) * P.derivative(H)
    # At S=-m verify the penultimate coefficient as a polynomial
    # identity in the rank parameter, independent of the slice above.
    m = PolynomialRing(QQ, "m").gen()
    e2 = 1 + (m - 2) * (2 - 2 * m) + (m - 2) * (m - 3) / 2
    assert 2 * (-m) * e2 - m * (m - 1) * (-m) == 4 * m**2 * (m - 2)


def main():
    pencil()
    tallies = Counter()
    for n in range(2, 8):
        for S in combinations(range(7), n):
            U = [r for r in ROOTS if sum(r[i] for i in S) == 1]
            if len(U) == 7:
                tallies["simple"] += 1
                continue
            assert len(U) > 7
            rows, counts, shared = residual(S, U)
            v, adj = geometry(S, counts, shared)
            d, placements = candidates(v, adj)
            assert set(v) <= {tuple(e) for g in rows for e in g.exponents()}
            assert (name(S) in HEIGHTS) == bool(placements)
            print(
                name(S),
                counts,
                shared,
                "vertices",
                len(v),
                "free",
                d,
                "placements",
                len(placements),
                flush=True,
            )
            tallies["mixed"] += 1
            tallies["angles"] += bool(counts)
            tallies["shared"] += bool(shared)
            tallies["flexible"] += bool(placements)
            tallies["placements"] += len(placements)
            tallies["free" + str(d)] += 1
            if placements:
                exposed(S, v, placements, rows)
    print(dict(tallies), flush=True)
    assert tallies["simple"] == 17 and tallies["mixed"] == 103
    assert tallies["angles"] == 50 and tallies["shared"] == 14
    assert tallies["flexible"] == 19 and tallies["placements"] == 24
    print("PASS E7 independent vertex reconstruction")


if __name__ == "__main__":
    main()
