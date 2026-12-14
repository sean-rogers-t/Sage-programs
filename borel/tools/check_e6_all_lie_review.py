"""E6 marking subgroups and explicit two-root deformation. Python 3.9+."""
from collections import Counter
from itertools import combinations

EDGES = {(0, 2), (1, 3), (2, 3), (3, 4), (4, 5)}
C = tuple(tuple(2 if i == j else -int(tuple(sorted((i, j))) in EDGES)
                for j in range(6)) for i in range(6))


def subtract(v, w, n):
    return tuple(a-n*b for a, b in zip(v, w))


def pairing(weight, coeff):
    return sum(a*b for a, b in zip(weight, coeff))


def simple(s, v):
    return subtract(v, C[s], v[s])


def root_data():
    """Track roots in simple coordinates as well as Dynkin labels."""
    start = C[0]
    coeff = {start: (1, 0, 0, 0, 0, 0)}
    queue = [start]
    for v in queue:
        for i in range(6):
            w = simple(i, v)
            a = tuple(c-v[i]*(j == i) for j, c in enumerate(coeff[v]))
            if w not in coeff:
                coeff[w] = a
                queue.append(w)
            assert coeff[w] == a
    pos = sorted(v for v in coeff if min(coeff[v]) >= 0)
    roots = pos + [tuple(-a for a in v) for v in pos]
    assert set(roots) == set(coeff) and len(coeff) == 72
    weights = [(1, 0, 0, 0, 0, 0)]
    for v in weights:
        for i in range(6):
            w = simple(i, v)
            if w not in weights:
                weights.append(w)
    assert len(weights) == 27
    return coeff, roots, sorted(weights)


COEFF, ROOTS, WEIGHTS = root_data()
LINES = tuple(range(36))
INDEX = {v: i for i, v in enumerate(ROOTS)}
REFL = tuple(tuple(INDEX[subtract(w, v, pairing(w, COEFF[v]))] % 36
                   for w in ROOTS[:36]) for v in ROOTS[:36])


def closure(S, a):
    """Close a set of root lines under the rank-two reflection relations."""
    done = set(S)
    pending = {a}
    while pending:
        i = pending.pop()
        for j in done:
            k = REFL[i][j]
            if k not in done and k != i:
                pending.add(k)
        done.add(i)
    return frozenset(done)


def systems():
    subs = {frozenset()}
    queue = list(subs)
    for S in queue:
        for i in LINES:
            if i in S:
                continue
            T = closure(S, i)
            if T not in subs:
                subs.add(T)
                queue.append(T)
    return subs


def components(S):
    left = set(S)
    parts = []
    while left:
        comp = [left.pop()]
        for i in comp:
            for j in list(left):
                if REFL[i][j] != j:
                    left.remove(j)
                    comp.append(j)
        parts.append(frozenset(comp))
    return tuple(sorted(parts, key=min))


def weyl():
    """The first 72 letters are roots, the final 27 are minuscule weights."""
    letters = ROOTS + WEIGHTS
    assert len(set(letters)) == 99
    index = {v:i for i, v in enumerate(letters)}
    generators = [bytes(index[simple(i, v)] for v in letters) for i in range(6)]
    tables = [p+bytes(range(99, 256)) for p in generators]
    seen = {bytes(range(99))}
    todo = list(seen)
    for p in todo:
        for g in tables:
            q = p.translate(g)
            if q not in seen:
                seen.add(q)
                todo.append(q)
    assert len(seen) == 51840
    return todo


def act(w, S):
    return frozenset(w[i] % 36 for i in S)


def sign(P):
    return (-1)**sum(i > j for i, j in combinations(P, 2))


def relative(S, w):
    return (-1)**sum(w[i] >= 36 for i in LINES if i not in S)


def fixed(S):
    return [w for w in WEIGHTS if all(not pairing(w, COEFF[ROOTS[i]]) for i in S)]


def fixed_lines(S):
    return [j for j in LINES if all(REFL[i][j] == j for i in S)]


def check_markings():
    """All proper systems with more than six reflection lines."""
    subs = systems()
    assert len(subs) == 5079
    high = [S for S in subs if 6 < len(S) < 36]
    count = Counter((len(S), len(fixed(S)), len(fixed_lines(S))) for S in high)
    assert count == {
        (7, 0, 1): 360, (7, 1, 2): 540, (8, 1, 2): 270,
        (9, 0, 0): 40, (10, 2, 1): 216, (11, 0, 1): 216,
        (12, 3, 0): 45, (15, 0, 1): 36, (16, 0, 1): 36, (20, 1, 0): 27,
    }
    print("5079 reflection subsets. High cases:", sorted(count.items()))
    W = weyl()
    # The sample cocharacter has coordinates in the simple coroot basis.
    h = (1, 2, 4, 8, 16, 32)
    value = tuple(pairing(v, h) for v in ROOTS + WEIGHTS)
    for r in (9, 12, 16, 20):
        S = min((T for T in high if len(T) == r), key=lambda T: sorted(T))
        orbit = {act(w, S) for w in W}
        assert orbit == {T for T in high if len(T) == r}
        N = [w for w in W if act(w, S) == S]
        cases = Counter(relative(S, w) for w in N)
        if r == 9:
            parts = components(S)
            assert sorted(map(len, parts)) == [3, 3, 3]
            perm = {w: tuple(parts.index(act(w, T)) for T in parts) for w in N}
            assert len(set(perm.values())) == 6
            assert all(relative(S, w) == sign(perm[w]) for w in N)
            def u(w):
                return tuple(sum(value[w[i]]**2 for i in T) for T in parts)
            def q(w):
                return sum(a*a for a in u(w))
            assert len(set(u(W[0]))) == 3
        else:
            assert set(cases) == {1}
            if r == 12:
                assert len(components(S)) == 1
                indices = [WEIGHTS.index(v)+72 for v in fixed(S)]
                def q(w):
                    return sum(value[w[i]]**2 for i in indices)
            elif r == 16:
                j, = fixed_lines(S)
                assert S == {i for i in LINES if REFL[i][j] == j}
                def q(w):
                    return value[w[j]]**2
            elif r == 20:
                v, = fixed(S)
                assert S == {i for i in LINES if not pairing(v, COEFF[ROOTS[i]])}
                j = WEIGHTS.index(v)+72
                def q(w):
                    return value[w[j]]
        assert len({q(w) for w in N}) == 1
        assert any(q(w) != q(W[0]) for w in W)
        print("Reflections", r, "normalizer", len(N), "relative signs", sorted(cases.items()))


def check_weights():
    w = (1, 0, 0, 0, 0, 0)
    z = simple(0, w)
    assert [v for v in WEIGHTS if not any(v[i] for i in (1, 3, 4, 5))] == sorted([w, z])
    assert all(abs(pairing(v, COEFF[a])) <= 1 for a in ROOTS for v in WEIGHTS)
    assert all(sum(pairing(v, COEFF[a]) == 1 for v in WEIGHTS) == 6 for a in ROOTS)
    assert all(sum(pairing(v, COEFF[a]) == 1 for a in ROOTS) == 16 for v in WEIGHTS)
    rest = set(WEIGHTS)
    orbits = []
    while rest:
        q = [rest.pop()]
        for v in q:
            for i in range(1, 6):
                b = simple(i, v)
                if b in rest:
                    rest.remove(b)
                    q.append(b)
        orbits.append(len(q))
    assert sorted(orbits) == [1, 10, 16]
    print("Two-root span, 6 doublets, 16 tangent factors, stabilizer orbits verified.")


if __name__ == "__main__":
    check_weights()
    check_markings()
