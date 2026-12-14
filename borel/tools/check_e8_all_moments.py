"""Exact low-Casimir exclusions and wall examples for E8_ALL_MOMENTS.md.

No Sage dependency. Dynamics on the six ordinary D6 labels, with
odds for the removed Cartan summand obtained by the dimension formula.
"""

from fractions import Fraction
from itertools import combinations
from math import prod

# Coordinates are doubled. The retained labels are d2,d3,d4,d5,d6,d7.
rho = (10, 8, 6, 4, 2, 0)


def coordinates(labels):
    d2, d3, d4, d5, d6, d7 = labels
    s = d2 + d3
    return (
        s + 2 * (d4 + d5 + d6 + d7),
        s + 2 * (d4 + d5 + d6),
        s + 2 * (d4 + d5),
        s + 2 * d4,
        s,
        d3 - d2,
    )


def casimir2(labels):
    return sum(x * (x + 2 * y) for x, y in zip(coordinates(labels), rho)) // 2


def small_labels(current=()):
    if len(current) == 6:
        if any(current):
            yield current
        return
    n = 0
    while casimir2(current + (n,) + (0,) * (5 - len(current))) < 1152:
        yield from small_labels(current + (n,))
        n += 1


def data(d):
    mu = coordinates(d)
    x = tuple(a + b for a, b in zip(mu, rho))
    k = casimir2(d)
    assert sum(mu) % 2 == 0 and sum(t * t for t in x) == 2 * k + 220
    u = sum(mu) // 2
    v = mu[0]
    a = 2 * u + v
    b = u + v
    assert a == sum(x * y for x, y in zip(d, (5, 7, 10, 8, 6, 4)))
    assert b == sum(x * y for x, y in zip(d, (3, 4, 6, 5, 4, 3)))
    # In each ratio cancel all factors unaffected by the top shift.
    p = prod(xi + xj + 2 for xi, xj in combinations(x, 2))
    g = 32 * prod(xi + xj for xi, xj in combinations(x, 2)) - p
    q = prod((x[0] + 2) ** 2 - r * r for r in x[1:])
    h = 12 * prod(x[0] ** 2 - r * r for r in x[1:]) - q
    assert g > 0 and h > 0
    return k, u, v, a, b, p, g, q, h


def low_range():
    n = left = right = 0
    negative = []
    for d in small_labels():
        k, u, v, a, b, p, g, q, h = data(d)
        full = k + 33 * a + 22 * b
        # Neither end present. The displayed integer has sign c.
        residual = full * g * h - 2 * a * u * p * h - 2 * b * v * q * g
        assert residual != 0
        n += 1
        if residual < 0:
            negative.append(d)
        if k < 34:
            # d1 variable and positive. Both intercept and slope positive.
            assert full * h - 2 * b * v * q > 0
            assert 176 * h - 4 * v * q > 0
            left += 1
        if k < 158:
            # d8 variable and positive. Both intercept and slope positive.
            assert full * g - 2 * a * u * p > 0
            assert 110 * g - 4 * u * p > 0
            right += 1
    assert (n, left, right) == (43110, 3, 90)
    assert sorted(negative) == [(0, 0, 0, 0, 0, d) for d in (18, 19)]
    print("low ranges (neither, positive 1, positive 8)", n, left, right)
    print("negative with both ends absent", negative)


def tests(weight):
    r"""Compute c, 33 D^2 log R and the harmonic and axial fourth tests.

    The last two entries are scaled as in E8_ALL_MOMENTS.md. They
    are controls at the given examples, without a universal nonzero claim.
    """
    x, y = weight[0], weight[-1]
    d = weight[1:-1]
    k, u, v, a, b, p, g, q, h = data(d)
    a += 4 * x + 2 * y
    b += 2 * x + 2 * y
    k = Fraction(k, 2)
    X = tuple(a + b for a, b in zip(coordinates(d), rho))

    def statistic(gamma, z):
        return (sum(r**4 for r in z) - gamma * sum(r * r for r in z) ** 2) / 16

    U = Fraction(23, 68)
    V = Fraction(25, 66)
    fourth = {t: statistic(t, X) - statistic(t, rho) for t in (U, V)}
    c = k
    J = -k * k
    for height, odds, increment, chi, shift in (
        (a, Fraction(p if x == 0 else 0, g), u, Fraction(33, 2), (1,) * 6),
        (b, Fraction(q if y == 0 else 0, h), v, Fraction(11), (2, 0, 0, 0, 0, 0)),
    ):
        t = chi - odds * increment
        var = (1 + odds) * (2 * k * chi / 33 - odds * increment**2)
        assert var >= 0
        c += height * t
        J += height * (33 * var - t * t - 2 * (55 + k) * t)
        for gamma in fourth:

            def change(z):
                return statistic(
                    gamma, tuple(a + b for a, b in zip(z, shift))
                ) - statistic(gamma, z)

            val = (1 + odds) * change(rho) - odds * change(X)
            if gamma == V:
                val -= (1 + gamma) * odds * (1 + odds) * increment**2
            fourth[gamma] += height * val
    # The base contribution -κ² - 110κ is required before c=0.
    J -= 110 * k
    return c, J, fourth[U], fourth[V]


if __name__ == "__main__":
    low_range()
    for weight, target in (
        ((0, 0, 0, 0, 0, 0, 20, 36), 2058726),
        ((135, 40, 0, 0, 0, 0, 0, 0), 81465345),
    ):
        c, J, angular, axis = tests(weight)
        assert c == 0 and J == target
        print(weight, "c", c, "J", J, "harmonic", angular, "axis", axis)
