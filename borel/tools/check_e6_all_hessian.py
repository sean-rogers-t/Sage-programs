"""Integer witnesses and finite exclusions for E6_ALL_HESSIAN.md."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product


I = range(6)
edges = ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3))
adj = [set() for i in I]
for i, j in edges:
    adj[i].add(j)
    adj[j].add(i)


def dot(v, w):
    return sum(a * b for a, b in zip(v, w))


def labels(v):
    return tuple(2 * v[i] - sum(v[j] for j in adj[i]) for i in I)


def e(i):
    return tuple(int(i == j) for j in I)


def reflect(v, i):
    w = list(v)
    w[i] -= labels(v)[i]
    return tuple(w)


def orbit(v):
    todo = [v]
    seen = {v}
    for v in todo:
        for i in I:
            w = reflect(v, i)
            if w not in seen:
                todo.append(w)
                seen.add(w)
    return todo


def rank_mod(rows, p=101):
    base = {}
    for v in rows:
        row = [x % p for x in v]
        for j in range(len(row)):
            a = row[j]
            if not a:
                continue
            if j not in base:
                base[j] = [(x * pow(a, -1, p)) % p for x in row]
                break
            row = [(x - a * y) % p for x, y in zip(row, base[j])]
    return len(base)


def invariant_bound(d):
    # Quotient Sym^d(V) by all differences m-s_i m. Its dual is
    # precisely the space of invariant degree-d polynomials on V.
    # Rank modulo a prime gives an upper bound for this dimension.
    monomials = list(combinations_with_replacement(I, d))
    rows = []
    for i in I:
        for mon in monomials:
            expansion = {(): 1}
            for j in mon:
                nxt = defaultdict(int)
                for k, a in enumerate(reflect(e(j), i)):
                    if a:
                        for term, b in expansion.items():
                            nxt[tuple(sorted(term + (k,)))] += a * b
                expansion = nxt
            rows.append([expansion.get(m, 0) - int(m == mon)
                         for m in monomials])
    return len(monomials) - rank_mod(rows)


A3inv = (
    (4, 3, 5, 6, 4, 2),
    (3, 6, 6, 9, 6, 3),
    (5, 6, 10, 12, 8, 4),
    (6, 9, 12, 18, 12, 6),
    (4, 6, 8, 12, 10, 5),
    (2, 3, 4, 6, 5, 4),
)
assert all(labels(row) == tuple(3 * x for x in e(i))
           for i, row in enumerate(A3inv))


def check_orbits():
    roots = orbit(e(0))
    pos = [v for v in roots if min(v) >= 0]
    ws = orbit(A3inv[0])
    assert len(roots) == 72 and len(pos) == 36 and len(ws) == 27
    assert sorted(w[0] for w in ws) == [-2] * 10 + [1] * 16 + [4]
    assert sum(Fraction(4, w[0]) for w in ws) == 45
    assert sorted(v[0] for v in pos) == [0] * 20 + [1] * 16
    assert sorted(abs(labels(v)[0]) for v in pos) == [0] * 15 + [1] * 20 + [2]
    for vectors in (ws, pos):
        assert rank_mod([[v[i] * v[j] for i in I for j in range(i + 1)]
                         for v in vectors]) == 21

    h = (0, 1, 3, 7, 11, 13)

    def gradient(d):
        return [sum(v[j] * dot(v, h) ** (d - 1) for v in ws) for j in I]

    def hessian(d, y):
        return [sum(v[j] * dot(labels(v), y) * dot(v, h) ** (d - 2)
                    for v in ws) for j in I]

    # All nonzero scalar denominators are suppressed.
    first = [gradient(d) for d in (2, 5, 6, 8)]
    assert rank_mod(first + [hessian(5, gradient(6))]) == 5
    assert rank_mod(first + [hessian(5, gradient(5))]) == 4
    assert rank_mod(first + [gradient(9)]) == 5
    print("Orbit counts and both symmetric-square ranks 21 passed.")
    print("Commutator witness rank 5 and dependent control rank 4 passed.")


def check_endpoints():
    candidates = [x for x in range(39, 16849, 23) if 16848 % x == 0]
    assert candidates == [39, 108, 936]
    assert [(24 * x - 1104 + 16848 // x) % 33
            for x in candidates] == [0, 27, 27]
    assert (24 * 39 - 1104 + 16848 // 39) // 33 == 8
    w, wc = A3inv[0], A3inv[5]
    solutions = []
    both = 0
    for d in product(*(range(1 + 24 // max(i, j)) for i, j in zip(w, wc))):
        if dot(w, d) == dot(wc, d) == 24:
            both += 1
            casimir3 = sum((d[i] + 2) * dot(row, d)
                           for i, row in enumerate(A3inv))
            if casimir3 == 702:
                solutions.append(d)
    assert solutions == [(1,) * 6]
    q = Fraction(-2, 11)
    assert 1 / q + 10 / (q + 2) == 0
    ratio = (q**2 - 4) * (-1 / q**2 - 10 / (q + 2)**2) / 2
    assert ratio == 66 and (234 - ratio) / 35 == Fraction(24, 5)
    print(f"Divisibility and all {both} two-endpoint tuples passed.")
    print("Only rho remains. Its Hessian ratios are 66 and 24/5.")


if __name__ == "__main__":
    check_orbits()
    assert [invariant_bound(i) for i in (1, 2, 3, 4)] == [0, 1, 0, 1]
    print("Invariant polynomial dimension bounds in degrees 1-4 passed.")
    check_endpoints()
