"""First-layer Newton summands in E6. Run with sage -python from borel.

Work in the root lattice. Determinant coefficients are quadratic forms
in all active Dynkin labels. PPL hulls and matrix arithmetic are exact.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd
from sage.all import QQ, ZZ, Polyhedron, PolynomialRing, matrix, vector

NODES = set(range(1, 7))
ADJ = {i: set() for i in NODES}
for i, j in [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4)]:
    ADJ[i].add(j)
    ADJ[j].add(i)
C = matrix(ZZ, [[2 if i == j else -int(j in ADJ[i])
                 for j in sorted(NODES)] for i in sorted(NODES)])
INV = (3*C.inverse()).change_ring(ZZ)
P = PolynomialRing(QQ, 'x', 6)
X = (None, *P.gens())


def name(s):
    return ''.join(map(str, sorted(s)))


def mirror(s):
    return tuple(sorted([None, 6, 2, 5, 4, 3, 1][i] for i in s))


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
        if (len(attach) != 1 or len(ADJ[attach[0]] & b) > 1
                or any(len(ADJ[i] & b) > 2 for i in b)):
            return False
    return all(len(ADJ[i] - set(s)) <= 1 for i in s)


def roots():
    v = [tuple(int(i == j) for j in range(6)) for i in range(6)]
    for r in v:
        w = C*vector(r)
        for i in range(6):
            z = list(r)
            z[i] -= w[i]
            if tuple(z) not in v:
                v.append(tuple(z))
    assert len(v) == 72
    return [r for r in v if sum(r) > 0]


ROOTS = roots()


def first_layer(s):
    """Quadratic rows via exterior expansion, independently of character APIs."""
    active = [i-1 for i in s]
    layer = [r for r in ROOTS if sum(r[i] for i in active) == 1]
    coeff = defaultdict(Counter)
    # vp is the wedge of the already selected roots in a coordinate basis
    def rec(start, vp, exp):
        if len(next(iter(vp))) == 5:
            n = vector(ZZ, 6)
            for b, a in vp.items():
                j, = set(range(6))-set(b)
                n[j] = a*(-1)**j
            v = INV*n
            for i in active:
                for j in active:
                    if i <= j and v[i]*v[j]:
                        coeff[i, j][exp] += v[i]*v[j]
            return
        for k in range(start, len(layer)):
            r = layer[k]
            up = Counter()
            for j, u in enumerate(r):
                if u:
                    for b, a in vp.items():
                        if j not in b:
                            sign = (-1)**sum(m > j for m in b)
                            up[tuple(sorted((*b, j)))] += sign*u*a
            nxt = {b: a for b, a in up.items() if a}
            if nxt:
                rec(k+1, nxt, tuple(m+n for m, n in zip(exp, r)))
    rec(0, {(): 1}, (0,)*6)
    return {ij: P(dict(v)) for ij, v in coeff.items()}


# The angular powers use the order of each chain starting at the attachment.
ANGULAR = {
    '14': ('2', '3', '3', '3'), '23': ('456',),
    '24': ('31', '56'), '34': ('2',), '35': ('42', '42'),
    '124': ('3', '3'), '125': ('43',), '134': ('2',),
    '135': ('42',), '145': ('3',), '146': ('3', '5'),
    '235': ('4', '4', '4'), '1235': ('4', '4'),
    '1346': ('5',), '12356': ('4',),
}
R_SUM = {
    '23': (X[2]+X[3]*(1+X[1]))**2,
    '35': X[3]*(1+X[1])+X[5]*(1+X[6]),
    '123': (X[2]+X[3])**2,
    '135': X[3]+X[5]*(1+X[6]),
    '1356': X[3]+X[5],
}


def remove(s, rows):
    r = R_SUM.get(name(s), P.one())
    for chain in ANGULAR.get(name(s), ()):
        h = P.one()
        for i in reversed(chain):
            h = 1+X[int(i)]*h
        r *= h
    q = P.zero()
    for (i, j), f in rows.items():
        a, rem = f.quo_rem(r)
        assert not rem and a*r == f
        q += a if i == j else 2*a
    return q


def poly(q):
    h = Polyhedron(vertices=q.exponents(), base_ring=QQ, backend='ppl')
    assert h.dim() == 5
    pts = sorted(tuple(map(int, v)) for v in h.vertices())
    index = {p: i for i, p in enumerate(pts)}
    adj = defaultdict(set)
    for a, b in h.bounded_edges():
        i = index[tuple(a)]
        j = index[tuple(b)]
        adj[i].add(j)
        adj[j].add(i)
    return [vector(ZZ, p) for p in pts], adj


def system(v, adj):
    edges = [(i, j) for i in sorted(adj) for j in sorted(adj[i]) if i < j]
    ids = {e: {e} for e in edges}
    # A 3-cycle forces all three scales to agree by noncollinearity.
    for i, j in edges:
        for k in adj[i] & adj[j]:
            a, b = ids[i, j], ids[tuple(sorted([i, k]))]
            if a is b:
                continue
            if len(a) < len(b):
                a, b = b, a
            for e in b:
                ids[e] = a
                a.add(e)
    gs = sorted({id(x): x for x in ids.values()}.values(),
                key=lambda z: (-len(z), min(z)))
    gids = {e: k for k, z in enumerate(gs) for e in z}
    # Compute each vertex displacement from 0 by a path, then impose
    # equality on every edge (including those outside the selected tree).
    paths = {0: matrix(ZZ, 6, len(gs))}
    bfs = [0]
    for i in bfs:
        for j in sorted(adj[i]):
            if j not in paths:
                z = paths[i]+matrix(ZZ, 6, len(gs))
                k = gids[tuple(sorted((i, j)))]
                z.set_column(k, z.column(k)+v[j]-v[i])
                paths[j] = z
                bfs.append(j)
    assert len(paths) == len(v)
    rows = []
    for i, j in edges:
        z = paths[j]-paths[i]
        k = gids[i, j]
        z.set_column(k, z.column(k)-v[j]+v[i])
        rows.extend(r for r in z.rows() if r)
    ker = matrix(QQ, len(rows), len(gs), rows).right_kernel_matrix()
    assert ker.nrows() >= 1
    sizes = [gcd(*(c for i, j in z for c in v[i]-v[j])) for z in gs]
    return gs, sizes, paths, ker


def assignments(s):
    rows = first_layer(s)
    v, adj = poly(remove(s, rows))
    gs, sizes, paths, ker = system(v, adj)
    # Anchor at a primitive edge even on the weight lattice.
    anchor = next(k for k, z in enumerate(gs)
                  if any(gcd(*(C*(v[i]-v[j]))) == 1 for i, j in z))
    assert sizes[anchor] == 1
    piv = [anchor]
    for i in sorted(range(len(gs)), key=lambda j: sizes[j]):
        if ker.matrix_from_columns(piv+[i]).rank() > len(piv):
            piv.append(i)
    R = ker.matrix_from_columns(piv).inverse()*ker
    out = []
    for coord in product(*[[QQ(j)/sizes[i] for j in range(sizes[i]+1)]
                           for i in piv[1:]]):
        frac = vector(QQ, [0, *coord])*R
        if not frac or min(frac) < 0 or max(frac) > 1:
            continue
        if any(f*n not in ZZ for f, n in zip(frac, sizes)):
            continue
        h = {tuple((p*frac).change_ring(ZZ)) for p in paths.values()}
        m = [min(c) for c in zip(*h)]
        out.append(sorted(tuple(t-u for t,u in zip(r,m)) for r in h))
    print(name(s), len(v), sum(map(len, gs)), ker.nrows(),
          len(out), flush=True)
    return out, rows



EXCEPTIONAL = {'12': (2, 2), '13': (3, 1), '15': (5, 1),
               '16': (1, 1), '136': (3, 1)}


def widths(points):
    return tuple(max(c)-min(c) for c in zip(*points))


def endpoint(s, hs, rows):
    key = name(s)
    j, count = EXCEPTIONAL[key]
    assert len(hs) == count and key not in ANGULAR and key not in R_SUM

    def score(u):
        return 2*u[j-1]+(u[0] if key == '136' else 0)

    top = max(score(e) for f in rows.values() for e in f.exponents())
    representatives = set()
    for f in rows.values():
        lead = P({e: a for e, a in f.dict().items() if score(e) == top})
        if lead:
            representatives.add(P(lead/lead.lc()))
    # The selected exposed polynomial is independent of the labels
    # up to scale. It is never zero by the label-independent hull.
    base, = representatives
    F = base.factor()
    assert F.value() == base
    choices = {(0,)*6}
    for f, e in F:
        w = widths(f.exponents())
        choices = {tuple(x+n*y for x, y in zip(u, w))
                   for u in choices for n in range(e+1)}
    for h in hs:
        mx = max(score(p) for p in h)
        w = widths([p for p in h if score(p) == mx])
        assert w not in choices
        print('  excluded', w, 'by', sorted(choices), flush=True)


def main():
    tally = Counter()
    for n in range(1, 7):
        for s in combinations(sorted(NODES), n):
            if n == 1:
                tally['ray'] += 1
            elif simple(s):
                tally['simple'] += 1
            else:
                tally['mixed'] += 1
                if s <= mirror(s):
                    tally['orbits'] += 1
                    out, rows = assignments(s)
                    if name(s) in EXCEPTIONAL:
                        endpoint(s, out, rows)
                    else:
                        assert not out
    print(dict(tally))
    assert tally['orbits'] == 27
    print('first-layer support and summand checks passed')


if __name__ == '__main__':
    main()
