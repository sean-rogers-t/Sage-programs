"""First layers and facet bounds in E8_ALL_BRANCH.md. Standard Python."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, gcd, prod


NODES = set(range(1, 9))
EDGES = ((1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8))
G = {i: set() for i in NODES}
for i, j in EDGES:
    G[i].add(j)
    G[j].add(i)


def unit(i):
    return tuple(int(i == j) for j in range(1, 9))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


C = [tuple(2 * (i == j) - (j in G[i]) for j in range(1, 9))
     for i in range(1, 9)]
B = [
    (4, 5, 7, 10, 8, 6, 4, 2),
    (5, 8, 10, 15, 12, 9, 6, 3),
    (7, 10, 14, 20, 16, 12, 8, 4),
    (10, 15, 20, 30, 24, 18, 12, 6),
    (8, 12, 16, 24, 20, 15, 10, 5),
    (6, 9, 12, 18, 15, 12, 8, 4),
    (4, 6, 8, 12, 10, 8, 6, 3),
    (2, 3, 4, 6, 5, 4, 3, 2),
]


def rank(rows):
    pivots = {}
    for row in rows:
        for i, base in pivots.items():
            if row[i]:
                row = tuple(base[i]*x - row[i]*y for x, y in zip(row, base))
                d = gcd(*row)
                if d > 1:
                    row = tuple(x//d for x in row)
        if any(row):
            pivots[next(i for i, c in enumerate(row) if c)] = row
    return len(pivots)


def roots():
    queue = [unit(i) for i in NODES]
    seen = set(queue)
    for v in queue:
        for i in NODES:
            w = list(v)
            w[i-1] -= dot(v, C[i-1])
            w = tuple(w)
            if w not in seen:
                seen.add(w)
                queue.append(w)
    assert len(seen) == 240
    return sorted(v for v in seen if min(v) >= 0)


def components(S):
    rest = NODES - set(S)
    while rest:
        h = {min(rest)}
        while True:
            add = set.union(*(G[i] for i in h)) & (rest - h)
            if not add:
                break
            h |= add
        rest -= h
        yield h


def simple(S, parts):
    if any(len(G[i] - set(S)) > 1 for i in S):
        return False
    for h in parts:
        attached = [j for i in S for j in (G[i] & h)]
        if len(attached) != 1 or len(G[attached[0]] & h) > 1:
            return False
        if any(len(G[i] & h) > 2 for i in h):
            return False
    return True


def code(S):
    return ''.join(map(str, sorted(S)))


# Independent active sets. D is numbered from the long end, with
# the two short ends last. D4 uses triality at the trivalent vertex.
def order(h):
    if max(len(G[i] & h) for i in h) == 3:
        return 'D', {
            '2345': (3, 4, 2, 5),
            '12345': (1, 3, 4, 2, 5),
            '23456': (6, 5, 4, 2, 3),
            '234567': (7, 6, 5, 4, 2, 3),
        }[code(h)]
    chain = [min(i for i in h if len(G[i] & h) <= 1)]
    while set(chain) != h:
        j, = (G[chain[-1]] & h) - set(chain)
        chain.append(j)
    return 'A', tuple(chain)


def arm(S, h):
    kind, chain = order(h)
    J = {}
    for i in S:
        if G[i] & h:
            j, = G[i] & h
            J[i] = 1 + chain.index(j)
    return kind, chain, J


def model(kind, h, k):
    """Anti-dominant attachment orbit in simple coroot pairings."""
    n = len(h)
    if not k:
        return {(0,)*n}
    if kind == 'A':
        return {tuple(int(i+1 in I)-int(i in I) for i in range(n))
                for I in combinations(range(n+1), k)}
    assert k in (1, n)
    if k == 1:
        vecs = [tuple(s*int(j == i) for j in range(n))
                for i in range(n) for s in (-1, 1)]
    else:
        vecs = [tuple(F(y, 2) for y in v) for v in product((-1, 1), repeat=n)
                if prod(v) == (-1)**n]
    return {tuple(w[j]-w[j+1] for j in range(n-1)) + (w[-2]+w[-1],)
            for w in vecs}


def angular(S, parts, layer):
    arms = [arm(S, h) for h in parts]
    for i in S:
        section = [v for v in layer if v[i-1]]
        data = [tuple(dot(v, C[j-1]) for _, h, _ in arms for j in h)
                for v in section]
        factors = [model(k, h, J.get(i, 0)) for k, h, J in arms]
        assert len(data) == prod(map(len, factors))
        assert set(data) == {sum(t, ()) for t in product(*factors)}
    key = []
    for kind, h, J in arms:
        js = sorted(J.values())
        if kind == 'A':
            js = min(js, sorted(len(h)+1-j for j in js))
            if max(js) == 1:
                continue
        key.append(kind + str(len(h)) + '.' + ''.join(map(str, js)))
    if len(key) == 2:
        assert code(S) in ('58', '158', '1258')
        assert arms[-1] == ('A', (6, 7), {5: 1, 8: 2})
        assert set(arms[0][2]) & set(arms[1][2]) == {5}
    return '+'.join(key) or '-'


EXPECTED = {
    '-': '14 23 25 35 46 146 235 257 357 468 1468 2357',
    'A2.112': '125 236 1257 2368',
    'A2.112+A2.12': '1258',
    'A2.12': '47 147 258 358 2358',
    'A3.113': '237',
    'A3.12': '15 36 157 368',
    'A3.12+A2.12': '158',
    'A3.123': '126 1268',
    'A3.13': '48 148',
    'A4.114': '238',
    'A4.12': '26 268',
    'A4.124': '127',
    'A4.13': '37',
    'A4.2': '57',
    'A4.2+A2.12': '58',
    'A5.125': '128',
    'A5.13': '27',
    'A5.14': '38',
    'A6.12': '12',
    'A6.14': '28',
    'D4.14': '16 168',
    'D5.15': '17',
    'D5.5': '68',
    'D6.16': '18',
}


def covariances(S, parts, layer):
    if len(S) != 2:
        return set()
    i, j = S
    ratios = set()
    for h in parts:
        if not (G[i] & h and G[j] & h):
            continue
        # Measure a scalar proportional to the identity covariance,
        # averaging the squared pairing with one simple coroot.
        def scalar(a):
            data = [dot(v, C[min(h)-1]) for v in layer if v[a-1]]
            assert not sum(data)
            return F(sum(x*x for x in data), len(data))
        t = scalar(i)/scalar(j)
        if t == 1:
            v = [B[i-1][k-1] - B[j-1][k-1] for k in S]
            assert any(v) and prod(v) >= 0
        else:
            ratios.add(max(t, 1/t))
    return ratios


def orbit(i, S):
    queue = [unit(i)]
    seen = set(queue)
    for v in queue:
        for j in NODES - set(S):
            if v[j-1]:
                w = tuple(x-v[j-1]*c for x, c in zip(v, C[j-1]))
                if w not in seen:
                    seen.add(w)
                    queue.append(w)
    return seen


def facet_coeffs(S, layer):
    used = set()
    coeffs = {}
    for i in NODES:
        if rank(v for v in layer if not v[i-1]) != 7:
            continue
        group = orbit(i, S)
        assert not (used & group)
        for u in group:
            assert gcd(*u) == 1
            assert min(dot(u, v) for v in layer) == 0
            assert rank(v for v in layer if not dot(u, v)) == 7
            assert all(dot(u, B[j-1]) == B[j-1][i-1] for j in S)
        used |= group
    for j in S:
        coeffs[j] = sum(dot(u, B[j-1]) for u in used)
    return coeffs


def main():
    assert all(dot(C[i], B[j]) == (i == j) for i in range(8) for j in range(8))
    positive = roots()
    assert len(positive) == 120
    simple_count = mixed = independent = 0
    table = defaultdict(list)
    mins, ratios, cov = [], [], set()
    for r in range(2, 9):
        for S in combinations(sorted(NODES), r):
            parts = list(components(S))
            layer = [v for v in positive if sum(v[i-1] for i in S) == 1]
            assert rank(layer) == 8
            assert (len(layer) == 8) == simple(S, parts)
            if len(layer) == 8:
                simple_count += 1
                continue
            mixed += 1
            if not any(i in S and j in S for i, j in EDGES):
                independent += 1
                table[angular(S, parts, layer)].append(code(S))
            cov |= covariances(S, parts, layer)
            for j, c in facet_coeffs(S, layer).items():
                mins.append(c)
                ratios.append(F(sum(B[j-1]), c))
    assert (simple_count, mixed, independent) == (22, 225, 49)
    assert table == {k: v.split() for k, v in EXPECTED.items()}
    assert cov == {F(4, 3), F(3, 2), F(8, 5), F(9, 5), F(5, 4), F(5, 3), F(2)}
    assert min(mins) == 25 and max(ratios) == F(91, 48)
    assert factorial(8)*25**8 < 7*2**93
    assert 51**8 < 4*50**8 and 3**8 < 2**(49+8)
    print('E8: 120 positive roots, 22 simple multiactive, 225 mixed.')
    print('176 adjacent, 49 independent. Angular data and covariance checked.')
    print('Facet coefficient minimum:', min(mins),
          'maximum height/coefficient:', max(ratios))


if __name__ == '__main__':
    main()
