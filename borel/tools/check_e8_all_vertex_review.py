"""Independent check of the E8 mixed vertex prime. Run with sage -python.

No import from the distance and finite-field proof. The positive roots
come from the norm equation. The residual Newton hull is reconstructed
by a minimum-weight basis oracle and exact polyhedra. A characteristic
zero line tests all complementary assignments.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod, gcd
from sage.all import QQ, ZZ, Polyhedron, PolynomialRing, matrix, vector

N = set(range(8))
EDGES = [(0, 2), (2, 3), (1, 3), (3, 4), (4, 5), (5, 6), (6, 7)]
A = [
    [int(i == j) * 2 - int((min(i, j), max(i, j)) in EDGES) for j in range(8)]
    for i in range(8)
]
B = matrix(ZZ, A).inverse()
assert B.denominator() == 1
Q = PolynomialRing(QQ, "z", 8)
x = Q.gens()

# Integer norm equation in highest-root box.
R = [
    r
    for r in product(*(range(d + 1) for d in (2, 3, 4, 6, 5, 4, 3, 2)))
    if sum(t * t for t in r) - sum(r[i] * r[j] for i, j in EDGES) == 1
]
assert len(R) == 120


def dot(a, b):
    return sum(c * d for c, d in zip(a, b))


def name(I):
    return "".join(str(i + 1) for i in sorted(I))


def letter(i):
    return tuple(int(i == j) for j in range(8))


def subtract(a, b):
    return tuple(c - d for c, d in zip(a, b))


def unit(f):
    return f / f.constant_coefficient()


def factors(I, U):
    """Recover divisibilities by factorization of parent summands and ranks."""
    parents = defaultdict(set)
    terms = {}
    for i in I:
        terms[i] = Q({r: 1 for r in U if r[i]})
        q = terms[i] // x[i]
        assert q * x[i] == terms[i] and q.constant_coefficient() == 1
        dec = q.factor()
        assert dec.value() == q
        for f, e in dec:
            assert e == 1
            parents[Q(unit(f))].add(i)
    divisors = {}
    angular = {}
    shared = None
    for f, H in parents.items():
        others = sum((terms[i] for i in I - H), Q(0))
        roots = list(map(tuple, others.exponents())) + list(map(tuple, f.exponents()))
        d = 8 - matrix(ZZ, roots).rank()
        if d >= 3:
            pivots = [i for i in N if f[letter(i)]]
            assert len(pivots) == 1
            angular[pivots[0] + 1] = int(d - 2)
            divisors[f] = int(d - 2)
        if (
            len(H) >= 2
            and len(f.variables()) > 1
            and not set(others.variables()) & set(f.variables())
        ):
            assert shared is None
            g, r = sum(terms[i] for i in H).quo_rem(f)
            assert not r and not set(g.variables()) & set(f.variables())
            assert len(g.factor()) == 1 and g.factor()[0][1] == 1
            shared = name(H), len(f.variables()) - 1
            divisors[g] = shared[1]
    sh = {j: 0 for j in N - I}
    reduced = []
    for f, e in divisors.items():
        supp = [tuple(map(int, r)) for r in f.exponents()]
        assert set(f.coefficients()) == {1}
        reduced.append((supp, e))
        for j in N - I:
            d = [dot(A[j], r) for r in supp]
            a, b = divmod(-sum(d), len(d))
            assert not b
            sh[j] += a * e
            assert {
                r[:j] + (r[j] - t - a,) + r[j + 1 :] for r, t in zip(supp, d)
            } == set(supp)
    return reduced, sh, (angular, shared)


def insert(basis, r):
    """Fraction-free row reduction with pivot-indexed rows."""
    w = r
    for j in range(8):
        if not w[j]:
            continue
        if j not in basis:
            basis[j] = w
            return True
        y = basis[j]
        t = tuple(a * y[j] - b * w[j] for a, b in zip(w, y))
        d = gcd(*t)
        if not d:
            return False
        w = tuple(a // d for a in t)
    return False


def weight(I):
    return tuple(
        int(a) for a in B * vector(ZZ, [j + 2 if j in I else 0 for j in range(8)])
    )


def chamber(I, U, D):
    """Minimize by projected column independence. Compute
    the convex hull plus the positive inactive coordinate cone."""
    lam = weight(I)
    rays = [letter(j) for j in N - I]

    def minimizer(c):
        independent = {}
        assert insert(independent, lam)
        ordered = sorted(U, key=lambda r: (dot(c, r), r))
        v = [0] * 8
        for r in ordered:
            if insert(independent, r):
                for j, b in enumerate(r):
                    v[j] += b
                if len(independent) == 8:
                    break
        assert len(independent) == 8
        for supp, e in D:
            r = min(supp, key=lambda r: (dot(c, r), r))
            v = [a - e * b for a, b in zip(v, r)]
        return tuple(v)

    initial = rays + [letter(j) for j in I] + [tuple(-a for a in letter(j)) for j in I]
    found = {minimizer(c) for c in initial}
    while True:
        p = Polyhedron(vertices=list(found), rays=rays, base_ring=QQ, backend="ppl")
        more = set()
        eq = p.equations_list()
        h = p.inequalities_list() + eq + [[-x for x in a] for a in eq]
        for row in h:
            b, *c = map(ZZ, row)
            c = list(map(int, c))
            assert all(c[i] >= 0 for i in N - I)
            v = minimizer(c)
            if b + dot(c, v) < 0:
                more.add(v)
        if not more:
            break
        assert more.isdisjoint(found)
        found |= more
    assert p.dim() == 7 and set(tuple(map(int, v)) for v in p.vertices()) == found
    v = sorted(found)
    mask = {a: 0 for a in v + rays}
    # Rays always have a different active total than a vertex.
    assert not set(v) & set(rays)
    for k, row in enumerate(p.inequalities_list()):
        b, *c = map(ZZ, row)
        c = list(map(int, c))
        for a in v + rays:
            value = dot(c, a) + (b if a in found else 0)
            assert value >= 0
            if not value:
                mask[a] |= 1 << k
    edges = set()
    walls = set()
    for i, a in enumerate(v):
        for b in v[i + 1 :] + rays:
            common = mask[a] & mask[b]
            if sum(1 for c in mask if (mask[c] & common) == common) != 2:
                continue
            if b in found:
                edges.add((a, b))
            else:
                walls.add((a, b.index(1)))
    return v, edges, walls


def graph(I, U, D, sh):
    """Obtain every chamber translate, including the edge at a wall."""
    reps, ends, walls = chamber(I, U, D)

    def reflect(v, j):
        return v[:j] + (v[j] - dot(A[j], v) + sh[j],) + v[j + 1 :]

    for v, j in walls:
        w = reflect(v, j)
        if v != w:
            ends.add(tuple(sorted((v, w))))
    V = list(reps)
    idx = {v: i for i, v in enumerate(V)}
    maps = [[] for _ in sh]
    for v in V:
        for act, j in zip(maps, sh):
            u = reflect(v, j)
            if u not in idx:
                idx[u] = len(V)
                V.append(u)
            act.append(idx[u])
    edges = {tuple(sorted((idx[a], idx[b]))) for a, b in ends}
    queue = list(edges)
    for i, j in queue:
        for act in maps:
            e = tuple(sorted((act[i], act[j])))
            if e not in edges:
                queue.append(e)
                edges.add(e)
    adj = [set() for _ in V]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    return V, adj, len(reps)


def triangles(V, adj):
    edges = [(i, j) for i, a in enumerate(adj) for j in a if i < j]
    idx = {t: i for i, t in enumerate(edges)}
    links = list(range(len(edges)))

    def rep(i):
        while links[i] != i:
            links[i] = links[links[i]]
            i = links[i]
        return i

    for p, (i, j) in enumerate(edges):
        for k in adj[i] & adj[j]:
            if k > j:
                a = rep(p)
                links[rep(idx[i, k])] = a
                links[rep(idx[j, k])] = a
    return {(i, j): rep(p) for p, (i, j) in enumerate(edges)}


def assignment_shapes(V, adj):
    """One fraction per triangle class. Impose all cycle relations."""
    classes = triangles(V, adj)
    dist = Counter(classes.values())
    lengths = defaultdict(int)
    for (a, b), i in classes.items():
        lengths[i] = gcd(lengths[i], *subtract(V[a], V[b]))
    anchor = max((i for i in lengths if lengths[i] == 1), key=dist.get)
    assert any(
        gcd(*subtract(V[a], V[b])) == 1 for (a, b), i in classes.items() if i == anchor
    )
    queue = [max(range(len(V)), key=lambda k: len(adj[k]))]
    paths = {queue[0]: []}
    tree = set()
    variables = {anchor: 0}
    for a in queue:
        for b in sorted(adj[a]):
            if b in paths:
                continue
            queue.append(b)
            edge = tuple(sorted((a, b)))
            tree.add(edge)
            i = classes[edge]
            variables.setdefault(i, len(variables))
            paths[b] = paths[a] + [(variables[i], subtract(V[b], V[a]))]
    assert len(queue) == len(V)
    if len(lengths) == 1:
        return 0, []
    for i in lengths:
        variables.setdefault(i, len(variables))
    steps = {variables[i]: d for i, d in lengths.items()}
    piv = {0: {0: 1}}

    def eliminate(row):
        while row:
            lead = max(row)
            if lead not in piv:
                g = gcd(*row.values())
                piv[lead] = {j: k // g for j, k in row.items()}
                return
            a, b = piv[lead][lead], row[lead]
            row = {i: a * k for i, k in row.items()}
            for i, c in piv[lead].items():
                row[i] = row.get(i, 0) - b * c
            row = {k: c for k, c in row.items() if c}

    for (a, b), i in classes.items():
        if (a, b) in tree:
            continue
        cycle = paths[a] + [(variables[i], subtract(V[b], V[a]))]
        rows = [defaultdict(int) for _ in range(8)]
        for side, sgn in ((cycle, 1), (paths[b], -1)):
            for j, d in side:
                for k, c in enumerate(d):
                    if c:
                        rows[k][j] += sgn * c
        for row in rows:
            eliminate({j: c for j, c in row.items() if c})
        if len(piv) == len(variables):
            return 0, []
    free = sorted(set(steps) - set(piv))
    assignments = []
    for params in product(*(range(steps[j] + 1) for j in free)):
        if not any(params):
            continue
        y = {i: Fraction(k, steps[i]) for i, k in zip(free, params)}
        for j, row in sorted(piv.items()):
            y[j] = sum(
                (Fraction(-q, row[j]) * y[i] for i, q in row.items() if i != j),
                Fraction(0),
            )
        if any(not 0 <= c <= 1 or steps[i] % c.denominator for i, c in y.items()):
            continue
        # Sum the exact integral edge increments along tree paths.
        num = {i: c.numerator for i, c in y.items()}
        den = {i: c.denominator for i, c in y.items()}
        point = [
            tuple(sum(d[k] * num[i] // den[i] for i, d in paths[b]) for k in range(8))
            for b in range(len(V))
        ]
        for (a, b), i in classes.items():
            j = variables[i]
            assert all(
                c * den[j] == d * num[j]
                for c, d in zip(subtract(point[b], point[a]), subtract(V[b], V[a]))
            )
        assignments.append(point)
    return len(free), assignments


def leading_blocks(I, U, i):
    """Prove proportionality by rank. Compute the two graded determinants."""
    H = [r for r in U if not r[i]]
    J = [r for r in U if r[i] == 1]
    M = matrix(QQ, H)
    L = B.matrix_from_rows(sorted(I))
    assert M.stack(L).rank() == M.rank() + 1
    assert all(a > 0 for a in L.column(i))
    assert M.stack(matrix(QQ, J)).rank() == 8
    first = M.row_space().basis_matrix()
    accepted = matrix(QQ, [weight(I)]).stack(first)
    size = accepted.nrows()
    full = accepted.stack(matrix(QQ, J))
    T = full.matrix_from_rows(full.pivot_rows()).inverse()
    assert T.nrows() == 8
    return [(R, vector(QQ, R) * T) for R in H + J], size


def characteristic_zero(I, U, D, i, k, width):
    """Factor the minimum-x_i face on a rational x_k line."""
    A = PolynomialRing(QQ, "t")
    t = A.gen()
    values = [A(a) for a in (23, 29, 31, 37, 41, 43, 47, 53)]
    values[k] *= t

    def monomial(r):
        return prod(a**b for a, b in zip(values, r) if b)

    data, cut = leading_blocks(I, U, i)
    P = matrix(A, cut - 1, cut - 1)
    J = matrix(A, 8 - cut, 8 - cut)
    for r, w in data:
        if not r[i]:
            assert not w[0] and not any(w[cut:])
            u = w[1:cut]
            P += u.column() * u.row() * monomial(r)
        elif cut < 8:
            u = w[cut:]
            J += u.column() * u.row() * monomial(r)
    q = P.det() * (J.det() if cut < 8 else 1)
    d = prod(sum(monomial(r) for r in supp if not r[i]) ** e for supp, e in D)
    rem, tail = q.quo_rem(A(d))
    assert not tail
    rem = rem.shift(-rem.valuation())
    assert rem.degree() == width
    dec = rem.factor()
    assert dec.value() == rem
    possible = {0}
    for a, e in dec:
        possible = {k + a.degree() * l for k in possible for l in range(e + 1)}
    return possible


def exclude(I, U, D, V, cand):
    if not cand:
        return []
    tests = []
    for i in (0,):
        m = min(v[i] for v in V)
        face = [j for j, v in enumerate(V) if v[i] == m]
        for k in (1, 2, 3):

            def width(y):
                vals = [y[j][k] for j in face]
                return max(vals) - min(vals)

            W = width(V)
            if not any(0 < width(a) < W for a in cand):
                continue
            options = characteristic_zero(I, U, D, i, k, W)
            survivors = [a for a in cand if width(a) in options]
            if len(survivors) < len(cand):
                tests.append((i + 1, k + 1, sorted(options)))
                cand = survivors
                if not cand:
                    return tests
    raise AssertionError(name(I))


def main():
    stats = Counter()
    for n in range(2, 9):
        for nodes in combinations(range(8), n):
            I = set(nodes)
            U = [r for r in R if sum(r[j] for j in I) == 1]
            if len(U) == 8:
                stats["simple"] += 1
                continue
            assert len(U) > 8
            D, sh, (angular, shared) = factors(I, U)
            V, adj, n0 = graph(I, U, D, sh)
            d, cand = assignment_shapes(V, adj)
            assert d in (0, 1)
            tests = exclude(I, U, D, V, cand)
            print(name(I), angular, shared, n0, len(V), d, len(cand), tests, flush=True)
            stats["mixed"] += 1
            stats["angular"] += bool(angular)
            stats["shared"] += bool(shared)
            stats["vertices"] += len(V)
            stats["edges"] += sum(map(len, adj)) // 2
            stats["free"] += d
            stats["placements"] += len(cand)
            stats["rational tests"] += len(tests)
    print(dict(stats), flush=True)
    assert stats["simple"] == 22 and stats["mixed"] == 225
    assert stats["angular"] == 109 and stats["shared"] == 26
    assert stats["vertices"] == 113968 and stats["edges"] == 761476
    assert stats["free"] == 40 and stats["placements"] == 49
    assert stats["rational tests"] == 40
    print("PASS E8 independent vertex reconstruction")


if __name__ == "__main__":
    main()
