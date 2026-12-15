"""Finite controls for the E7 rational inverse and lift laws.

Use small wreath products, direct permutations, exact probabilities and
binary flags. These are group checks, not comparisons of reduced fibers.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial
from functools import reduce
from operator import xor


def polynomial(p, h, zero):
    out = Counter()
    for j in range(p + 1):
        coeff = F((h * zero if j == p else 1), h ** j * factorial(j))
        for i in range(j + 1):
            out[h * i] += coeff * (-1)**(j - i) * comb(j, i)
    return +out


def explicit(p, size, transform):
    # Top bit is j. A total with zero top bit has even flip parity.
    h = sum(a == transform(a) for a in range(size))
    R = {a ^ transform(a) for a in range(size)}
    laws = [Counter() for _ in range(size // 2)]
    cycles = [Counter() for _ in laws]
    for shifts in product(range(size), repeat=p):
        total = reduce(xor, shifts)
        if total >= size // 2:
            continue
        for perm in permutations(range(p)):
            pi = [size*perm[i] + (transform(a) ^ shifts[i])
                  for i in range(p) for a in range(size)]
            remaining = set(range(p*size))
            lengths = []
            while remaining:
                n = 1
                start = remaining.pop()
                a = pi[start]
                while a != start:
                    remaining.remove(a)
                    n += 1
                    a = pi[a]
                lengths.append(n)
            laws[total][lengths.count(1)] += 1
            cycles[total][tuple(sorted(lengths))] += 1
    for total, law in enumerate(laws):
        count = size**(p-1)*factorial(p)
        assert sum(law.values()) == count
        assert {k: F(v, count) for k, v in law.items()} == polynomial(
            p, h, total in R)
        assert all(cycles[total] == cycles[total ^ r] for r in R)


for p in (2, 3, 4, 5, 6):
    explicit(p, 2, lambda a: a)
for transform in (lambda a: a, lambda a: a ^ (a >> 2),
                  lambda a: ((a & 1) << 1) | ((a & 2) >> 1) | (a & 4),
                  lambda a: a ^ ((a >> 1) & 3)):
    for p in (2, 3):
        explicit(p, 8, transform)


def binary_spaces(n):
    spaces = [frozenset([0])]
    for V in spaces:
        for a in range(1, 1 << n):
            if a not in V:
                W = V.union(x ^ a for x in V)
                if W not in spaces:
                    spaces.append(W)
    return spaces


def rank(space, mask):
    n = len({v & mask for v in space})
    assert not n & (n - 1)
    return n.bit_length()-1


def event(X, Y, S, a, b):
    # Average direct conditional law over all totals on a toy U
    # with a surviving independent coordinates and radical rank b.
    h = 2**(1+a+b)
    probs = [F(0), F(0)]
    for i in (0, 1):
        probs[i] = polynomial(2, h, i)[0]
    num = 0
    for totals in product(*([X]*a+[Y]*b)):
        support = reduce(lambda v, w: v | w, totals, 0)
        num += probs[0]**((S & support).bit_count()) * (
            probs[1]**((S & ~support).bit_count()))
    return num/(len(X)**a*len(Y)**b)


spaces = binary_spaces(3)
assert len(spaces) == 16
flags = [(X, Y) for X in spaces for Y in spaces if X <= Y]
ordered, averaged = {}, {}
for X, Y in flags:
    law, mixed = [], []
    for S in range(1, 8):
        A = S & (S-1)
        assert rank(X, S)-rank(X, A) <= rank(Y, S)-rank(Y, A)
        law.append(event(X, Y, S, 1, 0))
        mixed.append((3*law[-1]+event(X, Y, S, 0, 1))/4)
    assert ordered.setdefault(tuple(law), X) == X
    assert averaged.setdefault(tuple(mixed), (X, Y)) == (X, Y)
assert len(ordered) == 16 and len(averaged) == len(flags)
print("Direct wreath actions, fixed counts, full cycle comparison and",
      len(flags), "nested binary flags passed.")
