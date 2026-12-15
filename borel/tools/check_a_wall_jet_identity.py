"""Check the weighted identity of A_WALL_JET.md section 8.

This standard-library test expands the two-, three-, and four-index sums
simultaneously. It checks all terms of the claimed equality after introducing
the triangle correction. The check uses arbitrary skew r with the cyclic
factor C left symbolic, so it does not require solving the sign equations.
"""

from itertools import combinations, permutations
from math import prod


def compositions(n, total):
    """All nonnegative n-tuples of the specified sum."""
    if n == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in compositions(n - 1, total - first):
            yield (first,) + tail


V = range(4)
PAIRS = list(combinations(V, 2))
TRIPLES = list(combinations(V, 3))


def check(negative, m, entries):
    r = [[0] * 4 for i in V]
    for (i, j), value in zip(PAIRS, entries):
        r[i][j] = value
        r[j][i] = -value
    A = [[0] * 4 for i in V]
    v = [[0] * 4 for i in V]
    D = 0
    for triple in negative:
        for i, j, k in permutations(triple):
            A[i][j] += m[k] * (r[i][k] - r[j][k])
            v[i][j] += m[k] * r[i][k]
            D += m[i] * m[j] * (m[k] * r[i][k])**2
    lhs = 0
    for i, j in PAIRS:
        B = sum(m[k] * (r[i][k] - r[j][k]) for k in V) - A[i][j]
        lhs += m[i] * m[j] * A[i][j] * B
    for i, j, k in negative:
        S = r[i][j] + r[j][k] + r[k][i]
        lhs -= m[i] * m[j] * m[k] * S * (A[i][j] + A[j][k] + A[k][i])
    Q = sum(m[i] * m[j] * v[i][j]**2 for i in V for j in V)

    # For a geometric skew matrix each C equals 1. Keep the full quadratic
    # instead to prove the stronger identity for unrestricted entries.
    tetra = 0
    for i, j, k in TRIPLES:
        a, b, c = r[i][j], r[j][k], r[k][i]
        C = -(a * b + b * c + c * a)
        if len(negative) == 2 and (i, j, k) not in negative:
            tetra += C
        if len(negative) == 4:
            tetra -= C
    assert 2 * lhs == Q + D + 2 * prod(m) * tetra, (negative, m, entries)


def main():
    if not __debug__:
        raise RuntimeError("Run the checker with assertions enabled.")
    # Exact interpolation for homogeneous polynomials of degrees 4 in m and
    # 2 in r. For degree d variables constrained to sum to d, the products
    # of binomials prod(binomial(x_i, a_i)) for |a| = d are cardinal at the
    # composition lattice. Their number is the dimension of polynomials of
    # degree at most d on this hyperplane. Homogeneity recovers the identity
    # in free variables. Four nodes suffice as each term involves at most four.
    count = 0
    for size in (0, 2, 4):
        for negative in combinations(TRIPLES, size):
            for m in compositions(4, 4):
                for r in compositions(6, 2):
                    check(negative, m, r)
                    count += 1
    assert count == 8 * 35 * 21
    print("Section 8: weighted identity on 8 triangle patterns")
    print("Verified all 5880 evaluations for exact polynomial interpolation")


if __name__ == "__main__":
    main()
