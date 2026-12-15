"""Independent integer check for E8_ALL_MOMENTS.md.

Enumerate the shifted D6 chamber by coordinates, then form all dominant
tensor shifts with their actual dimension weights. This checker uses no
ratios from the removed-top formulas or helpers of the first calculation.
"""

from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

pairs = [(i, j) for i in range(6) for j in range(i)]
spin = [z for z in product((1, -1), repeat=6) if prod(z) == 1]
vector = [
    tuple(k if i == j else 0 for i in range(6)) for j in range(6) for k in (2, -2)
]
rho = (10, 8, 6, 4, 2, 0)
assert len(spin) == 32 and len(vector) == 12


def chamber(limit=576):
    # x = 2(mu+rho) with sum x_i^2 < 4 limit + 220.
    bound = 4 * limit + 219

    def walk(z, free):
        if len(z) == 6:
            if z != rho:
                yield z
            return
        for x in range(abs(z[0]) + 2, isqrt(free) + 1, 2):
            yield from walk((x,) + z, free - x * x)

    for last in range(-isqrt(bound), isqrt(bound) + 1):
        yield from walk((last,), bound - last * last)


def dimension_weight(x):
    return prod(x[j] ** 2 - x[i] ** 2 for i, j in pairs)


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y))


def degree(x):
    return sum(k * k for k in x)


def labels(x):
    d = tuple((x[j] - x[j + 1]) // 2 - 1 for j in range(5))
    return d[4], (x[4] + x[5]) // 2 - 1, d[3], d[2], d[1], d[0]


def full(x, orbit):
    # Each record gives 2*(Casimir difference), dimension weight, and
    # the doubled translated weight. The first record is the top.
    dx = degree(x)
    result = []
    for shift in orbit:
        y = plus(x, shift)
        if not (y[0] > y[1] > y[2] > y[3] > y[4] > abs(y[5])):
            continue
        result.append(((degree(y) - dx) // 2, dimension_weight(y), y))
    assert result[0][2] == plus(x, orbit[0]) and len(result) > 1
    return result


def moments(records):
    weight = sum(v for _, v, _ in records)
    mean = sum(v * d for d, v, _ in records)
    square = sum(v * d * d for d, v, _ in records)
    return weight, mean, square


def table(x, orbit, k, reference):
    rec = full(x, orbit)
    z, m, s = moments(rec)
    assert z == len(orbit) * dimension_weight(x)
    assert m == z * reference and 33 * (s - z * reference**2) == 2 * k * reference * z
    z, m, s = moments(rec[1:])
    assert m <= z * reference
    return z, m, max(t[0] - x[0] for d, w, t in rec[1:])


def check():
    a1 = (5, 7, 10, 8, 6, 4)
    a8 = (3, 4, 6, 5, 4, 3)
    total = [0] * 3
    negative = []
    for x in chamber():
        d = labels(x)
        assert min(d) >= 0 and any(d)
        k = (degree(x) - 220) // 2
        a = sum(u * v for u, v in zip(a1, d))
        b = sum(u * v for u, v in zip(a8, d))
        z, t1, u = table(x, spin, k, 33)
        w, t8, v = table(x, vector, k, 22)
        assert u == (1 if any(d[:-1]) else -1)
        assert v == 0
        residual = k * z * w + a * t1 * w + b * t8 * z
        assert residual
        if residual < 0:
            negative.append(d)
        total[0] += 1
        if k < 34:
            # Compare the first two positive outer labels directly.
            p = [k * w + (a + 4 * i) * 33 * w + (b + 2 * i) * t8 for i in (1, 2)]
            assert p[1] > p[0] > 0
            total[1] += 1
        if k < 158:
            p = [k * z + (a + 2 * i) * t1 + (b + 2 * i) * 22 * z for i in (1, 2)]
            assert p[1] > p[0] > 0
            total[2] += 1
    assert total == [43110, 3, 90]
    assert sorted(negative) == [(0, 0, 0, 0, 0, d) for d in (18, 19)]
    print("independent chamber counts", total, "negative", negative)


def evaluate(x, left, right):
    # Direct mixture evaluation with no shifted-log difference formulas.
    a = (
        4 * left
        + 2 * right
        + sum(u * v for u, v in zip(labels(x), (5, 7, 10, 8, 6, 4)))
    )
    b = 2 * left + 2 * right + sum(u * v for u, v in zip(labels(x), (3, 4, 6, 5, 4, 3)))
    records = [
        (1 - a - b, [(0, 1, x)]),
        (-1, [(0, 1, rho)]),
        (a, full(x, spin)[int(left == 0) :]),
        (b, full(x, vector)[int(right == 0) :]),
    ]
    c = J = h = u = F()
    for power, entries in records:
        n = sum(w for _, w, _ in entries)

        def avg(f):
            return F(sum(w * f(y) for _, w, y in entries), n)

        v = avg(degree) / 4
        v2 = avg(lambda y: degree(y) ** 2) / 16
        fourth = avg(lambda y: sum(k**4 for k in y)) / 16
        c += power * v
        J += power * (33 * v2 - 34 * v * v)
        h += power * (fourth - F(23, 68) * v2)
        u += power * (fourth + v2 - F(91, 66) * v * v)
    return c, J, h, u


if __name__ == "__main__":
    check()
    assert evaluate((50, 8, 6, 4, 2, 0), 0, 36) == (
        0,
        2058726,
        F(-115478865, 34),
        F(-36442456, 11),
    )
    assert evaluate((50, 48, 46, 44, 42, -40), 135, 0) == (
        0,
        81465345,
        F(1221927525, 68),
        F(234004680, 11),
    )
    print("PASS independent examples and tensor moments")
