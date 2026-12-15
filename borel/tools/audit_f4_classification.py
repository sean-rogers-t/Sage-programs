"""Independent numerical steps in F4_CLASSIFICATION_AUDIT.md. Python 3.8+.

The alternating configurations are geometric inputs, not inferred here.
This computes bounds for all supports by individual fundamental coefficients.
It uses no project modules, precomputed character tables or finite rank sample.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial, prod


def determinant(rows):
    n = len(rows)
    return sum(
        (-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        * prod(row[j] for row, j in zip(rows, p))
        for p in permutations(range(n))
    )


def scalar(x, y):
    return sum(a*b for a, b in zip(x, y))


def divide_columns(cols, x):
    den = determinant(cols)
    return tuple(Q(determinant(cols[:i] + (x,) + cols[i+1:]), den)
                 for i in range(4))


def weyl_orbit(x, roots, coroots):
    seen = {x}
    todo = [x]
    while todo:
        y = todo.pop()
        for a, b in zip(roots, coroots):
            pairing = scalar(y, b)
            z = tuple(t - u*pairing for t, u in zip(y, a))
            if z not in seen:
                seen.add(z)
                todo.append(z)
    return seen


def supports():
    # All coordinates on the standard orthonormal frame.
    simple = ((0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1),
              tuple(Q(x, 2) for x in (1, -1, -1, -1)))
    coroots = tuple(tuple(Q(2*x, scalar(a, a)) for x in a) for a in simple)
    fundamental = ((1, 1, 0, 0), (2, 1, 1, 0),
                   tuple(Q(x, 2) for x in (3, 1, 1, 1)), (1, 0, 0, 0))
    assert abs(determinant(simple)) == abs(determinant(fundamental)) == Q(1, 2)
    coeff = []
    bounds = []
    for i, w in enumerate(fundamental):
        assert all(scalar(w, b) == int(i == j) for j, b in enumerate(coroots))
        c = divide_columns(simple, w)
        assert all(t > 0 and t.denominator == 1 for t in c)
        coeff.append(c)
        orbit = weyl_orbit(w, simple, coroots)
        radius = max(abs(x)+abs(y) for point in orbit for x, y in combinations(point, 2))
        assert radius == w[0]+w[1]
        bounds.append(radius)
    assert bounds == [2, 3, 2, 1]
    # 4! / covolume times 16 choices of signs, 4 largest coordinates,
    # and the integral 2 * int_0^(1/2) t^3 dt.
    assert factorial(4) * 2 * 16 * 4 * 2 * Q(1, 2)**4 / 4 == 96

    total = 0
    for k in range(2, 5):
        for active in combinations(range(4), k):
            c = 2 if active == (0, 3) else 1
            heights = {i: c*sum(coeff[i][j] for j in active) for i in active}
            assert sum(heights.values()) >= 14
            assert all(2*heights[i] >= 5*bounds[i] for i in active)
            total += 1
    assert total == 11
    assert 96 * Q(2, 5)**4 < 3


def valuation(n, p):
    assert n > 0
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


def classified_groups():
    # TS7 through TS14 have a single factor of 5. TS15 and TS16 need degree too.
    small = (660, 2520, 7920, 95040, 443520, 10200960, 244823040)
    large = (44352000, 495766656000)
    assert max(valuation(n, 5) for n in small) == 1
    assert max(valuation(n, 5) for n in large) == 3
    assert 96 < min(176, 276)
    assert valuation(360**2, 5) == 2
    assert min(valuation(360**4, 5), valuation((factorial(12)//2)**2, 5)) == 4
    assert 3**4 % 5 == 1
    for q in (3 % 5, 3**3 % 5):
        assert q**3 * (q**3+1) * (q-1) % 5
    assert 2**2 % 3 == 1
    q = 2 % 3
    assert q**2 * (q**2+1) * (q-1) % 3

    # The frame argument alone gives k >= m-3.
    assert prod(8-2**i for i in range(3)) == 168 < factorial(6)//2
    # Mixed: D >= 2L - 6g >= L + 8, L >= 14g >= 14.
    assert 2*14 - 6 == 14+8
    assert 7 * 2**(14+8-5) > 3 * 14**4
    assert 2 * 14**4 > 15**4
    # Rays 1,2,3: D >= 18d.
    assert 2*(12-3) == 18
    assert 7 * 2**(18-5) > 96 * 3**4
    # Ray 4: D >= 8d over the binary field, otherwise D >= 6d.
    # At d=1 use e>=4 in the symplectic case since 2e+1 is odd.
    assert min(3**5, 2**7, 2**8-1, 2**3*(2**4-1)) > 96
    assert 7 * 2**(16-5) > 96 * 2**4
    assert min(2**18, 2**8, 3**6) > 2**4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    supports()
    classified_groups()
    print("PASS: four Weyl orbits, eleven support inequalities, finite-group bounds")
