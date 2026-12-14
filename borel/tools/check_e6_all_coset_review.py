"""Exact finite checks for E6_ALL_COSET_REVIEW.md. Uses only Python's standard library."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod


@lru_cache(maxsize=None)
def partitions(n, largest=None):
    if n == 0:
        return ((),)
    limit = min(n, largest) if largest is not None else n
    return tuple(
        (i,) + rest
        for i in range(limit, 0, -1)
        for rest in partitions(n - i, i)
    )


@lru_cache(maxsize=None)
def class_size(shape):
    centralizer = prod(
        length**count * factorial(count)
        for length, count in Counter(shape).items()
    )
    return factorial(sum(shape)) // centralizer


def compare(shape, fixed, total):
    """Check moved proportion >= (p-2)/(p-1) times natural moved proportion."""
    p = sum(shape)
    b = p - shape.count(1)
    assert 0 <= fixed <= total
    return p * (p - 1) * (total - fixed) >= (p - 2) * b * total


def fixed_subsets(shape):
    # A fixed subset is a union of cycles. Expand the ordinary generating function.
    counts = [1] + [0] * sum(shape)
    for length in shape:
        for j in range(len(counts) - 1, length - 1, -1):
            counts[j] += counts[j - length]
    assert sum(counts) == 2 ** len(shape)
    return counts


def check_subsets():
    tested = 0
    for p in range(2, 31):
        for shape in partitions(p):
            f = shape.count(1)
            counts = fixed_subsets(shape)
            for k in range(1, p // 2 + 1):
                fixed, total = counts[k], comb(p, k)
                assert compare(shape, fixed, total)
                if f:
                    assert p * fixed <= f * total
                else:
                    assert (p - 1) * fixed <= total
                    if k >= 3:
                        assert (p - 1) * (p - 3) * fixed <= 3 * total
                tested += 1
    for p in (12, 162, 918, 1080):
        # A derangement of order two fixes exactly its own pairs.
        fixed = fixed_subsets((2,) * (p // 2))[2]
        assert (p - 1) * fixed == comb(p, 2)
    return tested


def wreath_counts(p, k):
    """Count elements by cycle type in the stabilizer of p/k blocks of size k."""
    r = p // k
    counts = Counter()
    for outer in partitions(r):
        partial = Counter({(): class_size(outer)})
        for d in outer:
            # In a d-cycle of blocks, choose the first d-1 bijections freely.
            # The return permutation fixes the last bijection and scales lengths by d.
            next_counts = Counter()
            for inner in partitions(k):
                lifted = tuple(d * t for t in inner)
                choices = factorial(k) ** (d - 1) * class_size(inner)
                for rest, multiplicity in partial.items():
                    shape = tuple(sorted(rest + lifted, reverse=True))
                    next_counts[shape] += multiplicity * choices
            partial = next_counts
        counts.update(partial)
    assert sum(counts.values()) == factorial(r) * factorial(k) ** r
    return counts


def check_blocks():
    tested = 0
    for p in range(12, 25):
        for k in range(2, p // 2 + 1):
            if p % k:
                continue
            counts = wreath_counts(p, k)
            for shape in partitions(p):
                # Fixed proportion equals the fraction of the class in a stabilizer.
                assert compare(shape, counts[shape], class_size(shape)), (p, k, shape)
                tested += 1
    small = (2,) * 5
    assert not compare(small, wreath_counts(10, 5)[small], class_size(small))
    return tested


def representative(shape):
    result = []
    for length in shape:
        start = len(result)
        result.extend(range(start + 1, start + length))
        result.append(start)
    return tuple(result)


def star_conjugates(g, a):
    p = len(g)
    conjugates = set()
    for b in range(p):
        t = list(range(p))
        t[a], t[b] = t[b], t[a]
        conjugates.add(tuple(t[g[t[i]]] for i in range(p)))
    return conjugates


def check_stars():
    tested = 0
    for p in range(2, 16):
        for shape in partitions(p):
            g = representative(shape)
            for a in range(p):
                if g[a] == a:
                    continue
                family = star_conjugates(g, a)
                short = g[g[a]] == a or g[g[g[a]]] == a
                assert len(family) == p - int(short)
                for h, j in combinations(family, 2):
                    assert sum(u != v for u, v in zip(h, j)) <= 6
                tested += 1
    return tested


def rotation_rank(shape):
    """Rank over F3 of 1-g on sum-zero inputs, modulo constant outputs."""
    g = representative(shape)
    p = len(g)
    basis = {}
    for i in range(p - 1):
        v = [0] * p
        v[i] += 1
        v[-1] -= 1
        v[g[i]] -= 1
        v[g[-1]] += 1
        row = [(x - v[-1]) % 3 for x in v[:-1]]
        for j, coefficient in enumerate(row):
            if not coefficient:
                continue
            if j not in basis:
                # Every nonzero scalar in F3 is its own inverse.
                basis[j] = [(x * coefficient) % 3 for x in row]
                break
            for h in range(j, p - 1):
                row[h] = (row[h] - coefficient * basis[j][h]) % 3
    return len(basis)


def check_rotations():
    tested = 0
    for p in range(3, 21):
        for shape in partitions(p):
            rank = rotation_rank(shape)
            index = p - len(shape)
            assert index - 2 <= rank <= index
            if 1 in shape:
                assert rank == index
            if p >= 12:
                assert compare(shape, 1, 3**rank), (shape, rank)
            tested += 1
    assert rotation_rank((2,) * 81) == 81
    assert rotation_rank((3,) * 54) == 106
    return tested


if __name__ == "__main__":
    print("Subset comparisons, 2 <= p <= 30:", check_subsets())
    print("Equal-block comparisons, 12 <= p <= 24:", check_blocks())
    print("Stars at moved letters, 2 <= p <= 15:", check_stars())
    print("Rotation ranks, 3 <= p <= 20:", check_rotations())
    print("Passed, including the p=10 negative control and p=162 boundary tests.")
