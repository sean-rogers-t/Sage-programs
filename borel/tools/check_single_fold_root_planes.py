"""Independent root checks for the two complex face-Hessian exclusions.

Generate all E roots from simple reflections in the Cartan frame. Count
common perpendicular roots for every pair directly. Also check the simple
coefficients of rho by both root summation and inverse Cartan row sums.
No representation bounds enter. The analytic checks remain proofs in the notes.
"""

from itertools import combinations

import sympy as sp


def inspect(rank):
    c = 2 * sp.eye(rank)
    for i, j in [(0, 2), (1, 3)] + [(k, k + 1) for k in range(2, rank - 1)]:
        c[i, j] = c[j, i] = -1
    pending = [tuple(int(i == j) for i in range(rank)) for j in range(rank)]
    seen = set(pending)
    cm = c.tolist()
    while pending:
        root = pending.pop()
        for i, row in enumerate(cm):
            other = list(root)
            other[i] -= int(sum(a * b for a, b in zip(root, row)))
            other = tuple(other)
            if other not in seen:
                seen.add(other)
                pending.append(other)
    assert len(seen) == {6: 72, 7: 126, 8: 240}[rank]
    positive = sorted(x for x in seen if min(x) >= 0)
    assert len(positive) * 2 == len(seen)
    mat = sp.Matrix(positive)
    gram = mat * c * mat.T
    assert set(gram.diagonal()) == {2}
    orth = [{j for j, inner in enumerate(row) if not inner} for row in gram.tolist()]
    counts = {2 * len(x & y) for x, y in combinations(orth, 2)}
    assert min(counts) > 0
    inv = c.inv()
    assert min(inv) > 0
    rho = mat.T * sp.ones(mat.rows, 1) / 2
    assert rho == inv * sp.ones(rank, 1)
    assert min(rho) == {6: 8, 7: sp.Rational(27, 2), 8: 29}[rank]
    print(f"E{rank}: {len(seen)} roots, minimum rho coefficient {min(rho)}, "
          f"common perpendicular counts {sorted(counts)}")


if __name__ == "__main__":
    for r in (6, 7, 8):
        inspect(r)

