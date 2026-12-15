"""Characteristic zero controls for A_STRICT_RADIAL_ZEROS.md."""
from itertools import combinations, product
import sympy as s


def test_grid():
    counts = [0, 0, 0]
    for size in (2, 3, 4):
        labels = list(product((0, 1), range(size)))
        for mask in range(1, 1 << len(labels)):
            support = [p for j, p in enumerate(labels) if mask & (1 << j)]
            if any(i != k and j != l for (i, j), (k, l) in combinations(support, 2)):
                continue
            counts[0] += 1
            rows, cols = map(set, zip(*support))
            assert len(rows) == 1 or len(cols) == 1
            if (2-len(rows))*(size+1) > 3 or 3*(size-len(cols)) > size+1:
                continue
            counts[1] += 1
            assert size == 2
    for a, b in product((-5, 1, 3), (-3, 1, 7)):
        rows = [(1, 0), (1, a), (0, 1)]
        cols = [(1, 0), (1, b), (0, 1)]
        labels = [(1, 2), (0, 0), (0, 1), (2, 0), (2, 1)]
        for k in range(1, 6):
            for chosen in combinations(labels, k):
                mat = s.Matrix([[x*y for x in rows[i] for y in cols[j]] for i, j in chosen])
                if mat.rank() == 4:
                    assert any((0, j) in chosen and (2, j) in chosen for j in (0, 1))
                    counts[2] += 1
                if k == 5:
                    assert mat.rank() == 4
    assert all(counts)
    print("grid supports, possible marginals, full-rank grids", counts)


def cubic():
    w, c, d, delta = s.symbols("w c d delta")
    den = c*w*w - delta*w + d
    t = w*(c*w*w + d)/den
    z = c*w*w + delta*t + d
    assert s.cancel(t - delta*t*t/z - w) == 0
    assert s.cancel(t - w - delta*w*w/den) == 0
    for a, b in combinations((-5, -2, -1, 1, 2, 4), 2):
        if a+b == 0:
            continue
        f = t.subs({c: 1, d: a*b, delta: a+b})
        assert s.limit((w-a)*f, w, a)*s.limit((w-b)*f, w, b) < 0
        assert s.limit(f.diff(w), w, s.oo) == 1
    print("cubic identities and opposite residues passed")


if __name__ == "__main__":
    test_grid()
    cubic()
