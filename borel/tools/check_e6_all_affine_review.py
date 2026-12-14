"""Independent integer checks for E6_ALL_AFFINE_REVIEW.md. Python 3."""

from fractions import Fraction
from itertools import product


I = tuple(range(6))
edges = ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3))
adj = [set() for _ in I]
for i, j in edges:
    adj[i].add(j)
    adj[j].add(i)


def unit(i):
    return tuple(int(j == i) for j in I)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def labels(x):
    return tuple(2 * x[i] - sum(x[j] for j in adj[i]) for i in I)


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def reflect(x, r):
    c = dot(labels(x), r)
    return tuple(a - c * b for a, b in zip(x, r))


def orbit(x, reflections):
    seen = {x}
    todo = [x]
    for r in todo:
        for s in reflections:
            y = reflect(r, s)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


def rank(vectors):
    base = {}
    for v in vectors:
        row = list(map(Fraction, v))
        for j in I:
            if not row[j]:
                continue
            if j not in base:
                base[j] = [a / row[j] for a in row]
                break
            row = [a - row[j] * b for a, b in zip(row, base[j])]
    return len(base)


roots = orbit(unit(0), [unit(j) for j in I])
pos = [r for r in roots if min(r) >= 0]
assert len(roots) == 72 and len(pos) == 36


def perpendicular_checks():
    for r in pos:
        perp = [s for s in pos if dot(labels(r), s) == 0]
        assert len(perp) == 15 and rank(perp) == 5
        assert len(orbit(perp[0], perp)) == 30
    for j in (0, 5):
        # In units of a third of a root.
        highest = (4, 3, 5, 6, 4, 2) if j == 0 else (2, 3, 4, 6, 5, 4)
        assert labels(highest) == tuple(3 * x for x in unit(j))
        weights = orbit(highest, [unit(i) for i in I])
        assert len(weights) == 27
        for r in pos:
            pairings = [dot(labels(x), r) for x in weights]
            assert set(pairings) == {0, -3, 3} and pairings.count(3) == 6
    print("Perpendicular systems and both minuscule weight counts passed.")


def path(i, j):
    todo = [(i,)]
    for nodes in todo:
        if nodes[-1] == j:
            return tuple(int(k in nodes) for k in I)
        for k in adj[nodes[-1]]:
            if k not in nodes:
                todo.append(nodes + (k,))
    raise AssertionError


def root_witness(d, active):
    if max(d) >= 2:
        i = d.index(max(d))
        return i, path(i, min(adj[i]))
    if len(active) > 1:
        i, j = sorted(active)[:2]
        return i, path(i, j)
    i = min(active)
    alpha = (1, 2, 2, 3, 2, 1)
    if i != 1:
        alpha = sub(alpha, unit(1))
    if i in (2, 4):
        alpha = sub(alpha, unit(3))
    return i, alpha


def layers():
    cases = 0
    selected = set()
    for d in product(range(3), repeat=6):
        active = {k for k in I if d[k]}
        if not active or d in (unit(0), unit(5)):
            continue
        i, alpha = root_witness(d, active)
        assert alpha in pos and labels(alpha)[i] == 1
        assert dot(d, alpha) >= max(2, d[i])
        assert any(alpha[k] for k in adj[i])
        cases += 1
        for i in active:
            selected.add((tuple(sorted(active)), i))

    counts = 0
    for active, i in sorted(selected):
        b = (set(active) - {i}) | adj[i]
        r = set(I) - b - {i}
        transverse = set()
        for j in b:
            # The grade-one roots computed directly, compared with the R orbit
            # of the simple root and its independent i-string.
            piece = {v for v in pos if all(v[l] == int(l == j) for l in b)}
            angular = orbit(unit(j), [unit(l) for l in r])
            expected = set(angular)
            if j in adj[i]:
                expected.update(reflect(v, unit(i)) for v in angular)
            assert piece == expected
            if j not in active:
                assert j in adj[i]
            transverse.update(angular)
            counts += 1
        assert rank(transverse) == 5 and all(x[i] == 0 for x in transverse)
    assert cases == 726 and len(selected) == 192
    print(f"{cases} root choices, {len(selected)} marked supports, {counts} first layers passed.")


def coprime(a, b):
    x = list(map(Fraction, a))
    y = list(map(Fraction, b))
    while x and not x[-1]:
        x.pop()
    while y:
        while len(x) >= len(y):
            c = x[-1] / y[-1]
            for j in range(1, len(y) + 1):
                x[-j] -= c * y[-j]
            while x and not x[-1]:
                x.pop()
        x, y = y, x
    return len(x) == 1


def edge_checks():
    count = 0
    for d in range(1, 17):
        for q in range(max(d, 2), d + 8):
            a = [q - k for k in range(d + 1)]
            w = [0] * (2 * d + 1)
            for i in range(d + 1):
                for j in range(i + 1, d + 1):
                    w[i + j] += (i - j) ** 2
            w.pop()
            assert coprime(a, w)
            for p in ([1] * (d + 1), [1, 1], [0] + [1] * d):
                assert coprime(a, p)
            count += 1
    print(f"{count} exact edge gcd checks passed.")


if __name__ == "__main__":
    perpendicular_checks()
    layers()
    edge_checks()
