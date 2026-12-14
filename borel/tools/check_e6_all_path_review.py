"""Exact finite checks for E6_ALL_PATH_REVIEW.md. Run with python -B."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, gcd

from check_e6_all_coset_review import (
    class_size,
    fixed_subsets,
    partitions,
    wreath_counts,
)


def check_permutations():
    subset_tests = block_tests = 0
    for p in range(4, 31):
        for shape in partitions(p):
            f = shape.count(1)
            if f == p:
                continue
            counts = fixed_subsets(shape)
            for k in range(2, p // 2 + 1):
                total = comb(p, k)
                assert counts[k] * p * (p - 1) <= (f * (f - 2) + p) * total
                assert f * (f - 2) <= (p - 4) * f
                subset_tests += 1
    for p in range(12, 25):
        for k in range(2, p // 2 + 1):
            if p % k:
                continue
            counts = wreath_counts(p, k)
            for shape in partitions(p):
                f = shape.count(1)
                if f == p:
                    continue
                assert counts[shape] * p * (p - 1) <= (p + (p - 4) * f) * class_size(shape)
                block_tests += 1
    # At a transposition a single-letter stabilizer violates the improved estimate.
    p = 162
    assert (p - 2) * (p - 1) > p + (p - 4) * (p - 2)
    print(f"Passed {subset_tests} subset and {block_tests} equal-block tests.")


def determinant(rows):
    """Bareiss elimination with row swaps, over the integers."""
    a = [list(r) for r in rows]
    n = len(a)
    previous = sign = 1
    for j in range(n - 1):
        if not a[j][j]:
            i = next((i for i in range(j + 1, n) if a[i][j]), None)
            if i is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sign *= -1
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                value = a[i][k] * a[j][j] - a[i][j] * a[j][k]
                assert value % previous == 0
                a[i][k] = value // previous
        previous = a[j][j]
    return sign * a[-1][-1]


def volume(points):
    """Five-dimensional normalized volume via a regular triangulation.

    Lift point i by T^i, T tending to positive infinity. At a candidate
    simplex S of six points, every other lifted point must strictly exceed
    the height of its interpolating plane. Use the highest nonzero power
    only, with barycentric coordinates from Cramer's rule.
    """
    rows = [(1,) + point for point in points]
    total = 0
    for simplex in combinations(range(len(points)), 6):
        base = [rows[i] for i in simplex]
        det = determinant(base)
        if det == 0:
            continue
        lower = True
        for i in range(simplex[-1]):
            if i in simplex:
                continue
            for j in reversed(range(6)):
                if simplex[j] < i:
                    break
                num = determinant(base[:j] + [rows[i]] + base[j + 1 :])
                if num:
                    lower = num * det < 0
                    break
            if not lower:
                break
        if lower:
            total += abs(det)
    return total


EDGES = {(1, 3), (3, 4), (4, 5), (5, 6), (2, 4)}
C = tuple(
    tuple(2 if i == j else -int(tuple(sorted((i, j))) in EDGES) for j in range(1, 7))
    for i in range(1, 7)
)
assert determinant(C) == 3


def simple_times_three(labels):
    return tuple(determinant(C[:j] + (labels,) + C[j + 1 :]) for j in range(6))


def basis(j):
    return tuple(int(j == i) for i in range(6))


@lru_cache(maxsize=None)
def orbit(labels):
    seen, todo = {labels}, [labels]
    while todo:
        x = todo.pop()
        for i, row in enumerate(C):
            y = tuple(v - x[i] * w for v, w in zip(x, row))
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return tuple(sorted(seen))


@lru_cache(maxsize=None)
def facets(labels):
    highest = simple_times_three(labels)
    vertices = [simple_times_three(x) for x in orbit(labels)]
    assert all((a - b) % 3 == 0 for x in vertices for a, b in zip(x, highest))
    assert all(sum(x[j] != 0 for x in orbit(labels)) > 2 for j in range(6))
    result = {}
    for j in range(6):
        assert highest[j] == max(x[j] for x in vertices)
        angular = [
            tuple((x[i] - highest[i]) // 3 for i in range(6) if i != j)
            for x in vertices if x[j] == highest[j]
        ]
        v = volume(angular)
        if v:
            result[j] = (len(orbit(basis(j))), highest[j], v)
    return result


def check_heights():
    cases = (
        (1, 1, "P", {1: 216, 2: 432}, 1080, 2),
        (3, 1, "Q", {2: 104976, 3: 17496}, 262440, 6),
        (3, 1, "P", {3: 52488, 6: 104976}, 787320, 6),
        (2, 2, "Q", {2: 89856}, 179712, 2),
        (2, 2, "P", {6: 89856}, 539136, 6),
    )
    for a, node, lattice, expected, degree, period in cases:
        for j in ([0, 5] if node == 1 else [1]):
            weight = tuple(a * x for x in basis(j))
            cycles = Counter()
            for k, (count, ht3, v) in facets(weight).items():
                if lattice == "Q":
                    factor = index = 1
                else:
                    factor = 1 if all(x % 3 == 0 for x in simple_times_three(basis(k))) else 3
                    index = 3 // factor
                assert (factor * ht3) % 3 == 0
                cycles[factor * ht3 // 3] += count * index * v
            assert cycles == expected and sum(h * n for h, n in cycles.items()) == degree
            for m in range(1, 13):
                ram = sum((h - gcd(h, m)) * n for h, n in cycles.items())
                assert (ram == 0) == (m % period == 0)
                assert ram % 2 == 0
            print(f"{a} omega_{j+1} on {lattice} has cycles {dict(cycles)}.")


def check_interpolation():
    """Test the annihilator in genus zero and its first excluded degree."""
    for m in range(1, 13):
        n = 6 * m
        # At consecutive nodes, alternating binomial weights are the unique
        # dependence on polynomial sections up through degree n-2.
        w = [(-1) ** i * comb(n - 1, i) for i in range(n)]
        moments = [sum(a * i**k for i, a in enumerate(w)) for k in range(n)]
        assert all(x == 0 for x in moments[:-1]) and moments[-1] != 0
        # With a pole allowance m the nullity for the remaining tests is m+1.
        # Fitting the first divisor determines the matches on the second one.
        samples = [i ** m + 3 for i in range(n)]
        assert sum(a * q * i ** (5 * m - 2) for i, (a, q) in enumerate(zip(w, samples))) == 0
        samples[-1] += Fraction(1, 2)
        assert sum(a * q for a, q in zip(w, samples)) != 0
    print("Passed genus-zero interpolation checks, including altered final values.")


if __name__ == "__main__":
    check_permutations()
    check_heights()
    check_interpolation()
