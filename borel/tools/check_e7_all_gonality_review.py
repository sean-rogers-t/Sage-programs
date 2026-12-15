"""Exact finite checks for the E7 ordered-line gonality review.

Python standard library only. All Lie vectors are in Dynkin coordinates,
except for the explicitly named coroot direction h.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb


n = 7
edges = [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (2, 4)]
C = [[2 * (i == j) for j in range(n)] for i in range(n)]
for i, j in edges:
    C[i - 1][j - 1] = C[j - 1][i - 1] = -1


def unit(j):
    return tuple(int(i == j) for i in range(n))


def orbit(x, indices=range(n)):
    queue = [x]
    seen = {x}
    for y in queue:
        for i in indices:
            z = tuple(a - y[i] * b for a, b in zip(y, C[i]))
            if z not in seen:
                seen.add(z)
                queue.append(z)
    return seen


def positive(x):
    return max(x, tuple(-a for a in x))


def lines(xs):
    return {positive(x) for x in xs}


def rank(rows):
    basis = {}
    for vector in rows:
        row = list(map(Fraction, vector))
        for i, a in enumerate(row):
            if not a:
                continue
            if i not in basis:
                basis[i] = [b / a for b in row]
                break
            row[:] = [u - a * v for u, v in zip(row, basis[i])]
    return len(basis)


def check_geometry_numbers():
    h = (2, 2, 3, 4, 3, 2, 1)
    dot_h = lambda y: sum(a * b for a, b in zip(y, h))
    assert tuple(map(dot_h, C)) == unit(0)
    roots = orbit(tuple(C[0]))
    assert roots == orbit(unit(0))
    root_lines = lines(roots)
    assert len(root_lines) == 63
    assert len(lines(orbit(unit(1)))) == 288
    rest = root_lines - {unit(0)}
    sizes = {}
    while rest:
        y = min(rest)
        block = lines(orbit(y, range(1, n)))
        assert block <= rest
        v = abs(dot_h(y))
        assert v not in sizes and all(abs(dot_h(z)) == v for z in block)
        sizes[v] = len(block)
        rest -= block
    assert sizes == {0: 30, 1: 32}
    assert len(roots) * (2**5 * 720) == 2903040
    print("Facet lines 63 and 288. D6 suborbits", sizes)

    weights = orbit(unit(6))
    assert len(weights) == 56
    assert Counter(map(dot_h, weights)) == Counter({0: 32, 1: 12, -1: 12})
    rows = []
    for a, b in combinations_with_replacement(range(n), 2):
        zero = sum(y[a] * y[b] for y in weights)
        axial = sum(dot_h(y)**2 * y[a] * y[b] for y in weights)
        assert zero == 12 * C[a][b]
        assert axial == 4 * C[a][b] + 4 * (a == b == 0)
        rows.append([zero] + [sum(dot_h(y) * y[i] * y[a] * y[b]
                                  for y in weights) for i in range(n)])
    assert rank(rows) == 8
    print("Minuscule projective Hessian. Rank including scale", rank(rows))


def bounds(n0, d, x, trace_bound, b_min):
    assert n0 > 4 * d
    assert (x + 1) * (n0 - x - 1) > n0 * d
    assert 4 * x < n0
    # Without counting the scheme of base points.
    if d <= 93:
        assert 2 * x * x < trace_bound * n0
    # With the base-scheme bound, including all mixed degrees.
    assert 2 * d * d < trace_bound * n0
    for s in range(2, 2 * x + 1):
        assert s * s - n0 * s + n0 * min(s, 2 * d) < 2 * n0 * trace_bound
    g_max = (d // b_min - 1)**2
    fixed = max((b * max(4, 2 * (d // b - 1)**2 + 2), b)
                for b in range(b_min, d + 1))
    assert fixed[0] < n0
    assert 84 * (g_max - 1) < 1451520
    print("N >=", n0, "d <=", d, "b >=", b_min,
          "g <=", g_max, "max fixed-point cost and b", fixed)


def check_bounds():
    n0 = 3636
    assert 63 * 2 > 104 and 63 * 30 // 2 > 104 and 288 > 104
    assert n0 - 287 >= n0 // 2 and n0 - 61 >= n0 // 2
    for d, x, a in [(72, 73, 3), (93, 95, 5), (104, 107, 6)]:
        bounds(n0, d, x, a, 6)
        bounds(comb(n0, 2), d, x, min(a, 5), 3)
    bounds(n0, 72, 73, 3, 3)
    bounds(16832, 104, 107, 5, 6)
    # Check the genus estimate on successive field generators.
    for l in range(2, 35):
        for step in range(2, l + 1):
            assert (step * Fraction(l - step, step)**2
                    + (step - 1) * (l - 1)) <= (l - 1)**2


if __name__ == "__main__":
    check_geometry_numbers()
    check_bounds()
