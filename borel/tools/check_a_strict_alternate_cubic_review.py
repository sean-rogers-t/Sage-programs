"""Independent integer controls for A_STRICT_CUBIC_REVIEW.md.

The multiplicity tests search for nonzero ordinary alternant Taylor
minors without using the two matroids.  The four-letter tests instead
use Jacobi--Trudi on the complete five-letter character.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod

import sympy as sp


def determinant(rows):
    """Bareiss determinant, with exact divisions checked."""
    n = len(rows)
    matrix = [list(row) for row in rows]
    sign = denominator = 1
    for i in range(n - 1):
        if not matrix[i][i]:
            other = next((j for j in range(i + 1, n) if matrix[j][i]), None)
            if other is None:
                return 0
            matrix[other], matrix[i] = matrix[i], matrix[other]
            sign *= -1
        pivot = matrix[i][i]
        row = matrix[i]
        for j in range(i + 1, n):
            multiple = matrix[j][i]
            for k in range(i + 1, n):
                value = matrix[j][k] * pivot - multiple * row[k]
                quotient, remainder = divmod(value, denominator)
                assert not remainder
                matrix[j][k] = quotient
        denominator = pivot
    return sign * matrix[n - 1][n - 1]


@lru_cache(None)
def parity_cap(counts, changes):
    return min(
        sum((m - t) ** 2 for m, t in zip(counts, reduced)) // 2
        for reduced in product(*(range(m + 1) for m in counts))
        if sum(reduced) == changes
    )


@lru_cache(None)
def excesses(size, total, least=0):
    if size == 0:
        return ((),) if total == 0 else ()
    return tuple(
        (i,) + rest
        for i in range(least, total // size + 1)
        for rest in excesses(size - 1, total - i, i)
    )


@lru_cache(None)
def jet_orders(counts, excess):
    if len(counts) == 0:
        return ((),) if excess == 0 else ()
    return tuple(
        tuple(i + a for i, a in enumerate(head)) + tail
        for first in range(excess + 1)
        for head in excesses(counts[0], first)
        for tail in jet_orders(counts[1:], excess - first)
    )


def arithmetic_jets(frequencies, letters):
    """Exact multiplicity via consecutive total excess over the denominator."""
    counts = tuple(Counter(letters).values())
    changes = sum((x - y) % 2 for x, y in zip(frequencies, frequencies[1:]))
    bound = parity_cap(counts, changes)

    @lru_cache(None)
    def jet(c, h):
        return tuple(comb(m, h) * c ** (m - h) if m >= h else 0 for m in frequencies)

    for excess in range(bound + 1):
        for orders in jet_orders(counts, excess):
            if determinant([jet(c, h) for c, h in zip(letters, orders)]):
                return excess
    raise AssertionError((frequencies, letters, bound))


def check_arithmetic_jets():
    tally = Counter()
    for n in range(2, 7):
        labels = (2, 3, 4, 5) if n <= 5 else (2, 3)
        for gaps in product(labels, repeat=n - 1):
            frequencies = tuple(sum(gaps[:i]) for i in range(n))
            for letters in combinations_with_replacement((-2, -1, 1, 2), n):
                if letters > tuple(-x for x in reversed(letters)):
                    continue  # simultaneous sign reversal
                order = arithmetic_jets(frequencies, letters)
                tally[order] += 1
                if not any(d % 2 for d in gaps):
                    predicted = sum(x + y == 0 for x, y in combinations(letters, 2))
                    assert order == predicted
    assert tally[3] and tally[4] and tally[9]
    print("Exact independent multiplicities", sum(tally.values()), dict(sorted(tally.items())))


def multiply(a, b):
    out = [0] * len(a)
    for j, x in enumerate(a):
        if x:
            for k, y in enumerate(b[: len(a) - j]):
                out[j + k] += x * y
    return out


def jacobi_trudi(freq, letters, limit):
    """Letters (x,dx) stand for x+dx*s. Retain through degree limit."""
    n = len(freq)
    assert len(letters) == n
    shape = tuple(k - i for i, k in enumerate(freq))[::-1]
    zero = [0] * (limit + 1)
    one = [1] + zero[1:]
    h = [one] + [zero] * freq[-1]
    for x, dx in letters:
        for i in range(1, len(h)):
            current = h[i - 1]
            h[i] = [
                value + x * current[k] + (dx * current[k - 1] if k else 0)
                for k, value in enumerate(h[i])
            ]
    terms = {0: one}
    for i, length in enumerate(shape):
        following = {}
        for used, coeff in terms.items():
            for j in range(n):
                if used & (1 << j) or length - i + j < 0:
                    continue
                nxt = used | (1 << j)
                sign = (-1) ** ((used >> j).bit_count())
                contribution = multiply(coeff, h[length - i + j])
                following[nxt] = [
                    x + sign * y
                    for x, y in zip(following.get(nxt, zero), contribution)
                ]
        terms = following
    return terms[(1 << n) - 1]


def check_four_letter_end():
    tally = 0
    steps = (1, 3, -2, -7)
    letters = tuple(zip((1, 1, -1, -1), steps))
    increments = (1, 3, 2, 7)
    cross = prod((increments[i] - increments[j]) for i in (0, 1) for j in (2, 3))
    for b1 in (3, 5, 7, 9):
        for gaps in product((2, 4, 6, 8), repeat=3):
            b = tuple(b1 + sum(gaps[:j]) for j in range(4))
            _, b2, b3, b4 = b
            det3 = (b3 - b2) * (b4 - b2) * (b4 - b3)
            assert det3 % 8 == 0
            dim = prod((y - x) // 2 for x, y in combinations(b, 2)) // 12
            assert jacobi_trudi(b, letters, 4) == [0, 0, 0, 0, -4 * cross * dim]
            # Move the positive pair together, fixing the two negative letters.
            pair = ((1, 1), (1, 1), (-1, 0), (-1, 0))
            assert jacobi_trudi((0, b2, b3, b4), pair, 1) == [0, -det3 // 8]
            # Five-letter series on t=s, subtract the full face before
            # testing the first surviving smoothing coefficient.
            limit = b1 + 1
            full = jacobi_trudi((0,) + b, pair + ((0, 1),), limit)
            for x, dx in pair:
                full = multiply(full, [-x, 1 - dx])
            face = jacobi_trudi(b, pair, limit)
            assert [u - v for u, v in zip(full, face)] == [0] * limit + [det3 // 8]
            tally += 1
    print("Four-letter face, derivative and full five-letter smoothing", tally)


def check_curvature():
    # Root values of a regular normal for (2,1,0,-1,-2).
    a = sp.Matrix([2, 3, 3, 2])
    b = sp.Matrix([3, 4, -2, -6])
    assert a.dot(b) == 0
    moments = sp.Matrix([x / y for x, y in zip(a, b)])
    positive = sp.diag(*(x / y**2 for x, y in zip(a, b)))
    variance = sum(a) * positive - moments * moments.T
    assert variance * b == sp.zeros(4, 1)
    tangent = sp.Matrix.hstack(*a.T.col_join(b.T).nullspace())
    restricted = tangent.T * variance * tangent
    assert restricted[0, 0] > 0 and restricted.det() > 0
    # Negative Hessian of the optimized log product on the quotient.
    weights = sp.Matrix([x * y**2 for x, y in zip(a, b)])
    quotient = sum(weights) * sp.diag(*weights) - weights * weights.T
    assert quotient * sp.ones(4, 1) == sp.zeros(4, 1)
    assert all(quotient[:i, :i].det() > 0 for i in range(1, 4))
    # Deleting radial information without the quotient loses strictness.
    assert variance.det() == quotient.det() == 0
    print("Two projective directions and three quotient directions checked")


if __name__ == "__main__":
    check_arithmetic_jets()
    check_four_letter_end()
    check_curvature()
