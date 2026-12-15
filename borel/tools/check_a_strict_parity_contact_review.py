"""Finite independent controls for A_STRICT_PARITY_CONTACT_REVIEW.md.

Run with Python 3 from borel/. Only the standard library is needed.
"""

from itertools import combinations, combinations_with_replacement, product
from math import prod


def matching_tests():
    """Allow both orientations on each low pair and arbitrary omitted slot."""
    cases = 0
    for d in range(5, 14):
        cycle = set(range(d))
        for bits in product((0, 1), repeat=d):
            if any(bits[i] and bits[i - 1] for i in cycle):
                continue
            successors = [{(i + 1) % d} for i in range(d)]
            low = set()
            for i, bit in enumerate(bits):
                if bit:
                    j = (i + 1) % d
                    successors[j].add(i)
                    low.add(frozenset((i, j)))
            for omitted in range(-1, d):
                active = cycle - {omitted}
                eliminated = set()
                for i in active:
                    j = (i + 1) % d
                    if j not in active:
                        continue
                    spare = active - {i, j} - successors[i] - successors[j]
                    if spare:
                        eliminated.add(frozenset((i, j)))
                assert set().union(*eliminated) == active
                assert all(pair in eliminated for pair in low if pair <= active)
                cases += 1
    return cases


def binary_tests():
    """Check the rank of the missing-root test on all supports up to four."""
    tests = 0
    for d in range(4, 25):
        for size in range(1, 5):
            for exps in combinations(range(d + 1), size):
                # Logarithmic differentiation 0,...,size-1 at -1
                # gives this determinant up to a sign.
                assert prod(j - i for i, j in combinations(exps, 2))
                if size <= 2:
                    if not any(i not in exps and i + 1 not in exps
                               for i in range(d)):
                        assert d == 4 and exps == (1, 3)
                tests += 1
        if d >= 5:
            for allowed in [(1, d - 1)] + [(j,) for j in range(1, d)]:
                assert any(i not in allowed and i + 1 not in allowed
                           for i in range(1, d - 1))
    return tests


def grade(p, changes):
    b = list(p)
    for i, e in changes:
        b[i] += e
    return tuple(sorted(b))


def row_grade_tests():
    """Exhaust small row lists determined by a first active pair.

    No character assumptions are imposed. Every pair must allow two mixed
    terms and every third derivative must allow some term. Require the rows
    needed by intervening powers. The lone extra slot supplies any missing row.
    """
    trials = 0
    survivors = set()
    active = tuple(range(4))
    for d in range(4, 13):
        for p in combinations_with_replacement(range(6), 4):
            if p[0]:
                continue
            for a in range(1, d):
                b = grade(p, ((0, a), (1, d - a)))
                trials += 1
                ok = True
                needed = set()
                for i, j in combinations(active, 2):
                    mixed = [m for m in range(1, d)
                             if grade(p, ((i, m), (j, d - m))) == b]
                    assert len(mixed) <= 2
                    if len(mixed) < 2:
                        ok = False
                        break
                    for m in mixed:
                        needed.update(range(p[i], p[i] + m + 1))
                        needed.update(range(p[j], p[j] + d - m + 1))
                    for k in set(active) - {i, j}:
                        if not any(grade(p, ((k, 1), (i, m), (j, d - 1 - m))) == b
                                   for m in range(d)):
                            ok = False
                            break
                if ok and len(needed - set(b)) <= 1:
                    survivors.add((d, p, b, tuple(needed - set(b))))
    assert survivors == {(4, (0,) * 4, (0, 0, 1, 3), (2,))}
    return trials


def pure_tests():
    """Forbid other slots of grade y-1 and test the triple derivatives."""
    trials = 0
    for d in range(4, 13):
        for s, t in product(range(-10, 16), repeat=2):
            if d - 1 in (s, t):
                continue
            p = (0, s, t)
            b = grade(p, ((0, d),))
            assert not all(any(grade(p, ((0, m), (j, d - 1 - m), (k, 1))) == b
                               for m in range(d)) for (j, k) in [(1, 2), (2, 1)])
            trials += 1
    return trials


def quartic_sign_test():
    """Absent doubled triples in the nilpotent (3,1) case."""
    for signs in product((-1, 1), repeat=4):
        same = next((i, j) for i, j in combinations(range(4), 2)
                    if signs[i] == signs[j])
        i, j = same
        k = next(k for k in range(4) if k not in same)
        # Two doubled triples and p_ij = -sigma give this linear system.
        a = signs[i]
        b = c = -2 * signs[i]
        d = signs[j]
        det = a * d - b * c
        assert det
        # Cramer's rule, keeping the common denominator.
        ik = 3 * (a - c)
        jk = 3 * (d - b)
        assert ik == jk
        assert 2 * ik * ik != (3 - signs[i] * signs[k]) * det**2


if __name__ == "__main__":
    print("cycle/omitted-slot cases", matching_tests())
    print("binary supports", binary_tests())
    print("mixed row lists", row_grade_tests())
    print("pure triple lists", pure_tests())
    quartic_sign_test()
    print("quartic signs passed")
