"""Exact checks of the conditional inverse-count law.

Enumerate small wreath actions directly on actual points. No inference from
these toy groups about the geometric permutation groups of exceptional types.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial


def distribution(p, a, c, reverse):
    counts = Counter()
    full = 0
    for offsets in product(range(a), repeat=p):
        if sum(offsets) % a != c:
            continue
        for perm in permutations(range(p)):
            pi = [a*perm[i]+(offsets[i]+(-x if reverse else x)) % a
                  for i in range(p) for x in range(a)]
            counts[sum(i == j for i, j in enumerate(pi))] += 1
            j, length = 0, 0
            while True:
                j = pi[j]
                length += 1
                if j == 0:
                    break
            full += int(length == a*p)
    expected = Q(1, p) if a == 1 or c else Q(0)
    if reverse:
        expected = Q(0) if p % 2 else Q(2, 3*p)
    assert Q(full, sum(counts.values())) == expected
    return [Q(counts[j], sum(counts.values())) for j in range(a*p+1)]


def formula(p, a, c, reverse):
    answer = [Q(0)]*(a*p+1)
    if reverse:
        a, c = 1, 0
    for j in range(p+1):
        coefficient = Q((1 if j < p else a*int(c == 0)), factorial(j)*a**j)
        for i in range(j+1):
            answer[a*i] += coefficient * (-1)**(j-i)*comb(j, i)
    return answer


def main():
    tests = 0
    for p in range(1, 6):
        for a in (1, 2, 3):
            for c in range(a):
                for reverse in ([False, True] if a == 3 else [False]):
                    actual = distribution(p, a, c, reverse)
                    assert actual == formula(p, a, c, reverse)
                    if p >= 2:
                        assert sum(j*x for j, x in enumerate(actual)) == 1
                    tests += 1
    # Pairwise independence need not be joint independence. Use c3=c1+c2.
    ps = [2, 3, 4]
    miss = [[distribution(p, 3, c, False)[0] for c in range(3)] for p in ps]
    from math import prod
    for mask in [(0, 1), (1, 2), (0, 2), (0, 1, 2)]:
        joint = sum(prod(miss[j][v[j]] for j in mask)
                    for a, b in product(range(3), repeat=2)
                    for v in [(a, b, (a+b) % 3)]) / 9
        independent = prod(sum(miss[j])/3 for j in mask)
        delta = 2*prod(Q((-1)**p, 3**p*factorial(p)) for p in ps)
        assert joint - independent == (delta if len(mask) == 3 else 0)
    # Direct arithmetic control in another type. In SL2 the standard map on
    # the split torus is (t-1/t)/2. Remove ramified targets before comparing
    # its two-letter symmetric law. This example also shows finite-q error.
    for q in [7, 11, 13, 31, 41, 101, 509, 1009]:
        count = Counter((t-pow(t, -1, q))*pow(2, -1, q) % q for t in range(1, q))
        good = [count[y] for y in range(q) if (y*y+1) % q]
        assert set(good) == {0, 2}
        assert abs(good.count(0)-good.count(2)) == 1
    print(tests, "exact distributions, ternary circuit and SL2 controls passed")


if __name__ == "__main__":
    main()

