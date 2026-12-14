"""Rational checks for E7_ALL_LOCAL_SPIN.md. Run with Python 3."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb


def check_vertex():
    # An independent check of the two candidate quartic products.
    e2 = -Q(5, 8)
    p2 = -Q(1, 12)
    a2 = (p2 - Q(5, 4)) / 2
    assert 2 * a2 * (6 * a2 + e2) == Q(37, 6)
    s2 = (p2 + e2) / 3
    ab = (6 * s2 - Q(5, 4)) / 4
    assert -2 * s2 * ab == -Q(17, 54)
    # Work with y=(a,a,a,-3a/2,-3a/2), a^2=1/6.
    z = (1, 1, 1, -Q(3, 2), -Q(3, 2))
    yy = {(i, j): Q(z[i] * z[j], 6) for i, j in combinations(range(5), 2)}
    w = {ij: y / (1 - y) for ij, y in yy.items()}
    assert all(sum(a for ij, a in w.items() if i in ij) == 0 for i in range(5))
    assert sum(1 / y for y in yy.values()) == -Q(10, 3)
    # Evaluate the quadratic-projector sum directly before row reduction.
    for m in (Q(1, 2), Q(1), Q(3, 2)):
        A, B = 2 * m + 3, 4 * m + 10
        total = Q(0)
        for k in (1, 3, 5):
            for I in combinations(range(5), k):
                ell = m * (k - 1)
                correction = Q(0)
                for (i, j), a in w.items():
                    if i in I and j in I:
                        correction += 2 * m * (1 + a)
                    if i not in I and j not in I:
                        correction += 2 * m * a
                mon = Q(1)
                for i in range(5):
                    if i not in I:
                        mon /= z[i]
                mon *= 6**((5 - k) // 2)
                total += mon * ((A + B) * ell - ell**2 - correction)
        assert total == -2 * m * (28 * m + 112) / 3
    print("Flat vertex. Quartic products, two-block rows and spin projector passed.")


def check_tail():
    inf = Q(6, 5)**3 * Q(4, 5)**6 * Q(8, 5)
    assert 4 * Q(24, 25) - 6 * Q(4, 25) == Q(72, 25)
    assert Q(72, 25) * inf > 2
    r = 27
    first = 4 * r**2 * comb(r + 9, 9) * Q(3, 8)**r
    ratio = Q(3 * (r + 1) * (r + 10), 8 * r**2)
    assert ratio < 1 and first / (1 - ratio) < 2
    print("Flat vertex. Infinite series derivative > 2 > absolute tail for d >= 26.")


def sign(p):
    inversions = sum(a > b for i, a in enumerate(p) for b in p[i + 1:])
    return (-1)**inversions


TERMS = [(p, sign(p)) for p in permutations(range(5))]
Z = -Q(3, 2)


def confluent(e):
    """Determinant at 1,1,1,z,z and its z log derivative."""
    coeff = {}
    for (_, v, w, i, j), s in TERMS:
        k = e[i] + e[j] - 1
        coeff[k] = coeff.get(k, 0) + s * e[v] * comb(e[w], 2) * e[j]
    return tuple(sum(k**r * c * Z**k for k, c in coeff.items())
                 for r in (0, 1))


def check_small():
    den, dden = confluent(range(5))
    assert den == (Z - 1)**6 and dden / den == Q(18, 5)
    for d in range(1, 26):
        value = deriv = Q(0)
        for size in (0, 2, 4):
            for I in combinations(range(5), size):
                e = [d + 8 - j if j in I else j for j in range(5)]
                diff = sum(e) - 10
                assert diff % 2 == 0 and (not size or diff >= 2 * d + 2)
                scale = Q(1, 6)**(diff // 2)
                v, w = confluent(e)
                value += v * scale
                deriv += w * scale
        assert den * deriv != dden * value
    print("Flat vertex. First derivative nonzero for all 25 smaller labels.")


if __name__ == "__main__":
    check_vertex()
    check_tail()
    check_small()
