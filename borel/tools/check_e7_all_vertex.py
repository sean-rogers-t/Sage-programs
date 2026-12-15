"""E7 first-layer angular factors and Newton summands. Run with sage -python.

The 103 mixed Dynkin supports use exact arithmetic. Symbolic cofactors
check uniform divisibility. One all-ones evaluation is used only for
the Newton hull, as justified in E7_ALL_VERTEX.md. Every nonzero
integral complementary placement has a recorded modular obstruction.
"""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from sage.all import (
    CartanType,
    RootSystem,
    matrix,
    vector,
    QQ,
    ZZ,
    PolynomialRing,
    Polyhedron,
    GF,
)

C = CartanType(["E", 7]).cartan_matrix()
Q = RootSystem(["E", 7]).root_lattice()
ROOTS = [tuple(ZZ(r[i]) for i in range(1, 8)) for r in Q.positive_roots()]
assert len(ROOTS) == 63
P = PolynomialRing(QQ, "x", 7)
X = [P(1), *P.gens()]


def hessian(S):
    m = matrix(P, 7, 7)
    for b in ROOTS:
        if sum(b[i - 1] for i in S) != 1:
            continue
        v = C * vector(ZZ, b)
        mon = prod(x**d for x, d in zip(P.gens(), b))
        for i, j in product(v.nonzero_positions(), repeat=2):
            m[i, j] += v[i] * v[j] * mon
    return m


def coeffs(S):
    m = hessian(S)
    ans = {}
    for i, j in combinations_with_replacement(S, 2):
        ans[i, j] = (-1) ** (i + j) * m.delete_rows([i - 1]).delete_columns(
            [j - 1]
        ).det()
    return {k: v for k, v in ans.items() if v}


ANGULAR = {
    "14": "2 2 3 3 3 3",
    "15": "W",
    "23": "4567",
    "24": "31 31 567",
    "25": "431 431",
    "34": "2 2",
    "35": "42 42 42",
    "45": "2",
    "46": "2 5 5 5 5",
    "47": "2 56 56",
    "57": "6 6 6 6",
    "124": "3 3 3",
    "125": "43 43",
    "134": "2 2",
    "135": "42 42",
    "145": "3",
    "146": "3 5 5",
    "147": "3",
    "235": "4 4 4 4",
    "236": "45",
    "237": "456",
    "246": "5 5 5",
    "247": "56",
    "346": "5 5",
    "356": "42",
    "357": "42",
    "456": "2",
    "457": "2",
    "467": "2 5 5 5",
    "1235": "4 4 4",
    "1246": "5",
    "1346": "5 5",
    "1456": "3",
    "1457": "3",
    "1467": "3 5",
    "2346": "5",
    "2356": "4 4",
    "2357": "4 4",
    "2367": "45",
    "2467": "5 5",
    "3467": "5",
    "3567": "42",
    "4567": "2",
    "12346": "5",
    "12356": "4",
    "12357": "4",
    "13467": "5",
    "14567": "3",
    "23567": "4 4",
    "123567": "4",
}
SHARED = {
    "23": "23",
    "25": "25",
    "35": "35",
    "123": "23",
    "135": "35",
    "256": "25",
    "257": "25",
    "356": "35",
    "357": "35",
    "1356": "35",
    "1357": "35",
    "2567": "25",
    "3567": "35",
    "13567": "35",
}


def chain(b):
    if b == "W":
        return 1 + X[4] * (1 + X[2]) * (1 + X[3]) + X[2] * X[3] * X[4] ** 2
    return sum(prod(X[int(j)] for j in b[:k]) for k in range(len(b) + 1))


def divisor(S):
    key = name(S)
    g = prod(chain(b) for b in ANGULAR.get(key, "").split())
    if key in SHARED:
        pair = SHARED[key]
        term = {
            2: X[2],
            3: X[3] * (1 + X[1] if 1 not in S else 1),
            5: X[5] * chain("" if 6 in S else "6" if 7 in S else "67"),
        }
        g *= sum(term[int(i)] for i in pair) ** {"23": 3, "25": 2, "35": 1}[pair]
    return P(g)


def quotient(S):
    g = divisor(S)
    if not g.is_one() or name(S) in WITNESSES:
        F = coeffs(S)
        U = {}
        for ij, f in F.items():
            a, r = f.quo_rem(g)
            assert not r
            U[ij] = a
        body = sum((1 if i == j else 2) * a for (i, j), a in U.items())
        return body, U
    k = S[0]
    R = matrix(
        ZZ,
        [
            [int(i == j) - int(j == k and i in S) for j in range(1, 8)]
            for i in range(1, 8)
            if i != k
        ],
    )
    B = R * hessian(S) * R.transpose()
    return B.det(), None


NODES = set(range(1, 8))
ADJ = {i: set() for i in NODES}
for i, j in [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4), (6, 7)]:
    ADJ[i].add(j)
    ADJ[j].add(i)


def name(s):
    return "".join(map(str, sorted(s)))


def pieces(s):
    left = NODES - set(s)
    while left:
        z = {min(left)}
        while True:
            y = z | ({j for i in z for j in ADJ[i]} & left)
            if z == y:
                break
            z = y
        left -= z
        yield z


def simple(s):
    for b in pieces(s):
        attach = [j for i in s for j in ADJ[i] & b]
        if (
            len(attach) != 1
            or len(ADJ[attach[0]] & b) > 1
            or any(len(ADJ[i] & b) > 2 for i in b)
        ):
            return False
    return all(len(ADJ[i] - set(s)) <= 1 for i in s)


def poly(q):
    h = Polyhedron(vertices=q.exponents(), base_ring=QQ, backend="ppl")
    assert h.dim() == 6
    pts = sorted(tuple(map(int, v)) for v in h.vertices())
    index = {p: i for i, p in enumerate(pts)}
    adj = defaultdict(set)
    for a, b in h.bounded_edges():
        i = index[tuple(a)]
        j = index[tuple(b)]
        adj[i].add(j)
        adj[j].add(i)
    return [vector(ZZ, p) for p in pts], adj


def assignments(s):
    body, rows = quotient(s)
    v, adj = poly(body)
    edges = [(i, j) for i in adj for j in adj[i] if i < j]
    i, j = next((i, j) for i, j in sorted(edges) if gcd(*(C * (v[i] - v[j]))) == 1)
    zero = vector(ZZ, 7)
    out = []

    # Each assigned neighbor forces an integral step on one known
    # segment. Intersect these lists. A forced assignment propagates
    # immediately, otherwise branch at a short list.
    def options(k, h):
        links = adj[k] & h.keys()
        if not links:
            return None
        d, u = min((gcd(*(v[k] - v[j])), j) for j in links)
        delta = (v[k] - v[u]).change_ring(QQ) / d
        choices = [h[u] + a * delta for a in range(d + 1)]
        for j in links - {u}:
            b = v[k] - v[j]
            t = next(i for i, x in enumerate(b) if x)

            def good(z):
                w = z - h[j]
                return 0 <= w[t] / b[t] <= 1 and b * w[t] == w * b[t]

            choices = [z for z in choices if good(z)]
        return choices

    def search(h, pool):
        while pool:
            k = pool.pop()
            opts = options(k, h)
            assert opts is not None
            if not opts:
                return
            if len(opts) == 1:
                h[k] = opts[0]
                pool.update(adj[k] - h.keys())
        if len(h) == len(v):
            if any(h.values()):
                out.append([tuple(map(ZZ, h[i])) for i in range(len(v))])
            return
        best = None
        for k in set(adj) - h.keys():
            opts = options(k, h)
            if opts is None:
                continue
            if best is None or len(opts) < len(best[1]):
                best = k, opts
                if len(opts) <= 2:
                    break
        k, opts = best
        for z in opts:
            search({**h, k: z}, adj[k] - h.keys())

    search({i: zero, j: zero}, (adj[i] | adj[j]) - {i, j})
    print(name(s), len(v), len(edges), len(out), flush=True)
    return v, out, rows, body


# Support, height in compact notation (226 means 2z2+z6), width
# coordinate, required width, prime. One witness per placement.
WITNESSES = defaultdict(list)
for row in """
12 2 3 1 547
12 2 3 2 509
12 2 3 3 547
13 1 2 1 541
13 1 2 2 541
15 5 4 1 523
16 6 3 2 503
26 2 1 2 509
26 -1 2 1 509
27 2 1 1 503
36 -1 3 1 523
56 5 1 1 503
57 5 3 1 599
67 6 1 1 509
136 36 3 1 523
156 15 1 2 509
157 15 1 1 509
167 16 1 3 503
267 226 1 2 509
267 26 1 1 503
367 36 1 1 523
567 556 1 1 503
1367 -1 2 1 509
1567 -1 2 1 503
""".splitlines():
    if row:
        s, h, k, c, p = row.split()
        WITNESSES[s].append((h, int(k) - 1, int(c), int(p)))


def modulus(f, k, p):
    d = f.dict()
    l = min(a[k] for a in d)
    r = max(a[k] for a in d)
    R = GF(p)
    line = [R(0) for _ in range(r - l + 1)]
    for a, b in d.items():
        line[a[k] - l] += R(b) * prod(
            R(x) ** e for x, e in zip((2, 3, 5, 7, 11, 13, 17), a)
        )
    assert line[0] and line[-1]
    G = PolynomialRing(R, "t")(line)
    choices = {0}
    for a, b in G.factor():
        choices = {j + a.degree() * u for j in choices for u in range(b + 1)}
    return sorted(choices)


def exclude(s, v, ans, rows, body):
    # Proportional cofactor rows give the same exposed polynomial for
    # every label, up to a nonzero scalar. Use a fixed test line.
    assert len(ans) == len(WITNESSES.get(name(s), []))
    for h, k, c, p in WITNESSES.get(name(s), []):

        def height(x):
            return (-1 if h.startswith("-") else 1) * sum(
                x[int(j) - 1] for j in h.lstrip("-")
            )

        M = max(map(height, v))
        face = [i for i, b in enumerate(v) if height(b) == M]

        def top(f):
            assert max(map(height, f.exponents())) <= M
            return P({a: b for a, b in f.dict().items() if height(a) == M})

        f = top(body)
        assert f and all(
            g.lc() * f == f.lc() * g for g in (top(g) for g in rows.values()) if g
        )
        choices = modulus(f, k, p)
        assert c not in choices

        def width(a):
            return max(a[i][k] for i in face) - min(a[i][k] for i in face)

        a = next(a for a in ans if width(a) == c)
        ans.remove(a)
        print("excluded", name(s), h, k + 1, c, p, choices, flush=True)
    assert not ans


def angles(s):
    # Check the vanishing-mass alternatives in the proof.
    blocks = list(pieces(s))
    g = divisor(s)
    if not g.is_one():
        assert max(len(a.variables()) for a, b in g.factor()) <= 5
    for b in set(ANGULAR.get(name(s), "").split()):
        j = 4 if b == "W" else int(b[0])
        (B,) = [z for z in blocks if j in z]
        I = set(s) & ADJ[j]
        assert I
        # The whole character (including its monomial shift)
        # must be the one attached at node j.
        paths = [tuple([0] * 7)]
        for r in paths:
            for i in B:
                a = list(r)
                a[i - 1] += int(i == j) - sum(C[i - 1, k] * r[k] for k in range(7))
                if tuple(a) not in paths:
                    paths.append(tuple(a))
        assert sum(prod(x**t for x, t in zip(P.gens(), a)) for a in paths) == chain(b)
        if len(I) == 1:
            (i,) = I
            assert any(A != B and {a for a in s if ADJ[a] & A} == {i} for A in blocks)
    if name(s) in SHARED:
        i, j = map(int, SHARED[name(s)])
        (B,) = [z for z in blocks if 4 in z]
        assert {a for a in s if ADJ[a] & B} == {i, j} and ADJ[i] & B == ADJ[j] & B == {
            4
        }


def main():
    tally = Counter()
    for n in range(1, 8):
        for s in combinations(sorted(NODES), n):
            if n == 1:
                tally["ray"] += 1
            elif simple(s):
                tally["simple"] += 1
            else:
                angles(s)
                v, ans, rows, body = assignments(s)
                tally["mixed"] += 1
                tally["placements"] += len(ans)
                tally["flexible"] += bool(ans)
                exclude(s, v, ans, rows, body)
    assert tally == dict(ray=7, simple=17, mixed=103, placements=24, flexible=19)
    print("PASS", dict(tally))


if __name__ == "__main__":
    main()
