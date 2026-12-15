"""Small exact controls for A_STRICT_ROUTE_CYCLES.md.

Uses Python's standard library. This verifies examples of the
cost inequalities and cyclic placements, not the geometric inputs.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations


@lru_cache(None)
def partitions(total, limit):
    """Partitions of total into simple loop-free lengths."""
    if not total:
        return ((),)
    return tuple(
        (first,) + tail
        for first in range(2, min(limit, total) + 1)
        for tail in partitions(total - first, first)
    )


def small_test(length):
    """The t-cost minima change slope only at 1/(i-1)."""
    count = 0
    for short in range(2, length):
        long = 2 * length - short
        for left in partitions(short, length + 1):
            for right in partitions(long, length + 1):
                for t in (Q(1, 3), Q(2, 5), Q(1, 2)):
                    D = 1 + t
                    pieces = left + right
                    bound = sum(min(i * t, D) for i in pieces)
                    strict = max(pieces) > length
                    assert bound > 2 * D or (bound == 2 * D and strict), (
                        length, short, pieces, t, bound
                    )
                    count += 1
    return count


def crossing_cost(parts, length, t):
    """Pick one cycle crossing the cliques, allowing any others."""
    D = 1 + t
    pair = min(2 * t, D)
    lower = [min(i * Q(1, 2), D) for i in parts]
    choices = []
    for j, size in enumerate(parts):
        cross = pair if size == 2 else D
        value = sum(lower) - lower[j] + cross
        # A crossing simple cycle longer than length costs strictly more.
        choices.append((value, size > length))
    return min(choices)


def large_test(length):
    count = 0
    for short in range(2, length):
        long = 2 * length - short
        for left in partitions(short, length + 1):
            for right in partitions(long, length + 1):
                for t in (Q(1, 2), Q(2, 3), Q(1), Q(5, 4), Q(4), Q(20)):
                    D = 1 + t
                    a, a_strict = crossing_cost(left, length, t)
                    b, b_strict = crossing_cost(right, length, t)
                    assert a + b > 2 * D or (
                        a + b == 2 * D and (a_strict or b_strict)
                    ), (length, short, left, right, t, a, b)
                    count += 1
    return count


def positions(length):
    """Keep vertices 0,...,length-2 and replace the last vertex."""
    count = 0
    witness_small_four = False
    for order in permutations(list(range(1, length - 1)) + [length]):
        other = (0,) + order
        if other == tuple(range(length - 1)) + (length,):
            continue
        changed = []
        for i, j in combinations(range(length - 1), 2):
            new = (other.index(j) - other.index(i)) % length
            if new != j - i:
                changed.append((i, j, new))
        assert changed
        # At large t every changed pair must be low and adjacent in
        # each cycle. Such pairs cannot form a matching.
        if all(j == i + 1 and new == length - 1 for i, j, new in changed):
            assert len({k for i, j, _ in changed for k in (i, j)}) < 2 * len(changed)
            # The adjacency-only test at small t=1/3 needs length >= 5.
            assert length == 4
            witness_small_four = True
        count += 1
    assert witness_small_four == (length == 4)
    return count


if __name__ == "__main__":
    print("small-cost partitions:", sum(small_test(n) for n in range(5, 10)))
    print("large-cost partitions:", sum(large_test(n) for n in range(4, 10)))
    print("different placements:", sum(positions(n) for n in range(4, 10)))
    # The bare small-order strict cost test fails at length four.
    t = Q(1, 3)
    assert 2 * t + 2 * t + (1 + t) == 2 * (1 + t)
    # The bare pair + pair + extra-cycle estimate ties at t = 1/2.
    t = Q(1, 2)
    assert 2 * min(2 * t, 1 + t) + 1 == 2 * (1 + t)
    print("endpoint controls passed")
