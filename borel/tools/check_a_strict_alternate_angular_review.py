"""Independent exact checks for A_STRICT_ANGULAR_REVIEW.md.

From borel run python -B tools/check_a_strict_alternate_angular_review.py.
The rectangular tests evaluate full Leibniz derivatives of the Weyl
numerator along two unrelated letter directions.
"""

from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import accumulate, combinations, permutations, product
from math import comb, lcm, prod

import sympy as sp


@lru_cache(None)
def permutation_data(n):
    return tuple(
        (perm, (-1) ** sum(i > j for i, j in combinations(perm, 2)))
        for perm in permutations(range(n))
    )


def det(rows):
    if not rows:
        return 1
    return sum(
        sign * prod(row[i] for row, i in zip(rows, perm))
        for perm, sign in permutation_data(len(rows))
    )


def principal_flag(nodes, twists):
    n = len(nodes)
    divisors = [prod(x - y for y in nodes if y != x) for x in nodes]
    multiple = lcm(*divisors)
    weights = [v * (multiple // u) for v, u in zip(twists, divisors)]
    moments = [
        sum(c * x**k for c, x in zip(weights, nodes))
        for k in range(2 * n - 1)
    ]
    flag = [
        k for k in range(n + 1)
        if det([moments[i : i + k] for i in range(k)])
    ]
    assert flag[0] == 0 and flag[-1] == n
    return flag


@lru_cache(None)
def vandermonde(values):
    return prod(y - x for x, y in combinations(values, 2))


@lru_cache(None)
def schur_over_content(shape, values):
    n = len(values)
    assert len(shape) <= n
    padded = shape + (0,) * (n - len(shape))
    powers = [j + a for j, a in enumerate(reversed(padded))]
    top = det([[x**j for j in powers] for x in values])
    content = prod(n - i + j for i, width in enumerate(shape) for j in range(width))
    return Fr(top, vandermonde(values) * content)


@lru_cache(None)
def rectangle(x, y, r, s):
    ans = Fr(0)
    for shape in product(range(r + 1), repeat=s):
        if any(i < j for i, j in zip(shape, shape[1:])):
            continue
        mate = tuple(s - sum(i >= j for i in shape) for j in range(r, 0, -1))
        ans += (
            (-1) ** sum(shape)
            * schur_over_content(shape, x)
            * schur_over_content(mate, y)
        )
    return ans


def derivatives(nodes, twists, x, y, top):
    """Raw log Taylor derivatives from the full permutation expansion."""
    n = len(nodes)
    moments = [0] * (top + 1)
    frequencies = Counter()
    for rows, sign in permutation_data(n):
        f = sum(nodes[i] * z for i, z in zip(rows, x + y))
        frequencies[f] += sign * prod(twists[i] for i in rows[len(x) :])
    for frequency, c in frequencies.items():
        for k in range(top + 1):
            moments[k] += c
            c *= frequency
    return moments


def check_rectangles():
    tally = Counter()
    for n in range(3, 7):
        for gaps in product((2, 3), repeat=n - 1):
            nodes = tuple(accumulate((0,) + gaps))
            twists = tuple((-1) ** m for m in nodes)
            flags = principal_flag(nodes, twists)
            changes = sum(g % 2 for g in gaps)
            for a, b in zip(flags, flags[1:]):
                assert b - a <= n - changes
                for q in range(a + 1, b):
                    p, r, s = n - q, q - a, b - q
                    degree = r * s + comb(p, 2) + comb(q, 2)
                    constant = None
                    for x, y in (
                        (tuple(range(1, p + 1)), tuple(range(-q, 0))),
                        (tuple(3**i for i in range(p)), tuple(-(2**i) for i in range(q))),
                        (tuple(i**2 + 2 for i in range(p)), tuple(2 - i for i in range(q))),
                    ):
                        actual = derivatives(nodes, twists, x, y, degree)
                        assert not any(actual[:-1])
                        expected = vandermonde(x) * vandermonde(y) * rectangle(x, y, r, s)
                        if constant is None:
                            assert actual[-1] and expected
                            constant = actual[-1] / expected
                        assert actual[-1] == constant * expected
                        tally[r * s] += 1
    assert tally[4] and tally[9]
    print("Log derivative tests by rectangular multiplicity", dict(sorted(tally.items())))


def check_wall_and_pairs():
    t, d, x, y, c, b, r, s = sp.symbols("t d x y c b r s")
    coeffs = sp.symbols("a0:5")
    f = sum(a * (t + d / 2) ** (2 * j) for j, a in enumerate(coeffs))
    derivatives = [f.diff(t, j).subs(t, 0) for j in range(5)]
    error = derivatives[3] - d * derivatives[4] / 2
    assert sp.series(error, d, 0, 2).removeO() == 0
    error = derivatives[1] - d * derivatives[2] / 2 + d**3 * derivatives[4] / 24
    assert sp.series(error, d, 0, 4).removeO() == 0
    assert sp.expand(f.subs(t, -d - t) - f) == 0

    potential = (x**2 - y**2) ** 2 + b * x**2 + c * y**2
    hess = sp.hessian(potential, (x, y))
    shifts = {
        b: sp.solve(hess[0, 0] - r * x**2, b)[0],
        c: sp.solve(hess[1, 1] - s * y**2, c)[0],
    }
    hess = hess.subs(shifts)
    dx, dy = [sp.factor(potential.diff(z).subs(shifts)) for z in (x, y)]
    assert sp.factor(hess.det() - (r * s - 64) * x**2 * y**2) == 0
    assert hess[0, 1] == -8 * x * y
    assert sp.factor(dx - (r - 8) * x**3) == 0
    assert sp.factor(dy - (s - 8) * y**3) == 0
    aligned = (dx * hess[0, 1] - dy * hess[0, 0]).subs(s, 64 / r)
    assert sp.factor(aligned + 8 * (r - 8) * x**2 * y * (x**2 - y**2)) == 0
    assert sp.factor((dx / x + dy / y).subs({y: -x, s: 64 / r}) - (r - 8)**2 * x**2 / r) == 0
    print("Wall shift, cubic cancellation, and aligned two-pair signs verified")


def check_mixed_columns():
    """Finite differences at distinct centers, allowing lower symmetric terms."""
    def value(x, y, z):
        p, q = len(x), len(y)
        cp, cq = Fr(1, p * (p**2 - 1)), Fr(1, q * (q**2 - 1))
        u, v = (sum(xx**j for xx in x) for j in (2, 3))
        w, t = (sum(yy**j for yy in y) for j in (2, 3))
        assert sum(x) == sum(y) == 0
        return (
            z**4 - 6 * z**2 * (cp * u + cq * w)
            - 4 * z * (cp * v - cq * t)
            + 3 * cp * u**2 / p + 3 * cq * w**2 / q
            - 6 * (p * q - 1) * cp * cq * u * w
            + 5 * z * u + 6 * z * w + 3 * t - 2 * v + 11 * z**3
        )

    def centered(vals):
        avg = Fr(sum(vals), len(vals))
        return tuple(x - avg for x in vals)

    count = 0
    for p, q in product(range(3, 9), range(2, 9)):
        x = centered([i**2 + 2 * i for i in range(p)])
        y = centered([i**3 + i for i in range(q)])
        y2 = sum(v**2 for v in y)
        cp, cq = Fr(1, p * (p**2 - 1)), Fr(1, q * (q**2 - 1))

        def second(i, dz):
            def diff(step):
                return sum(
                    a * b * value(
                        [u + a * step * ((j == i) - (j == p - 1)) for j, u in enumerate(x)],
                        [v * (1 + b * step * (not dz)) for v in y],
                        7 + b * step * dz,
                    )
                    for a, b in product((-1, 1), repeat=2)
                ) / (4 * step**2)
            return (4 * diff(1) - diff(2)) / 3

        entries = [[second(i, dz) for dz in (False, True)] for i in (0, 1)]
        for i, (ycol, zcol) in enumerate(entries):
            assert ycol == -24 * (p * q - 1) * cp * cq * (x[i] - x[-1]) * y2
            assert zcol == (-24 * 7 * cp + 10) * (x[i] - x[-1]) - 12 * cp * (x[i] ** 2 - x[-1] ** 2)
        assert det(entries) != 0
        count += 1
    print("Mixed rank-two witnesses with a larger first cluster", count)


def check_schur_lift():
    """The polar unit and an exact symbolic differentiation in an angular jet."""
    t, d = sp.symbols("t d")
    a, b, u, v, w, da, db, du, dv, dw = sp.symbols("a b u v w da db du dv dw")
    tilt = sp.Matrix([a + t * da, b + t * db])
    schur = sp.Matrix([[u + t * du, v + t * dv], [v + t * dv, w + t * dw]])
    vector = sp.Matrix([1, *tilt])
    hess = (d + t * 7) * vector * vector.T + sp.diag(0, schur)
    lift = sp.Matrix.vstack(-tilt.T, sp.eye(2))
    assert sp.expand(hess * lift - sp.Matrix.vstack(sp.zeros(1, 2), schur)) == sp.zeros(3, 2)
    assert sp.expand(lift.T * hess.diff(t) * lift - schur.diff(t)) == sp.zeros(2)
    m = sp.symbols("m:3")
    image = hess * sp.Matrix(m)
    assert sp.expand(image[1:, :] - tilt * image[0] - schur * sp.Matrix(m[1:])) == sp.zeros(2, 1)
    print("Exact differentiated Schur lift and projection verified")


if __name__ == "__main__":
    check_rectangles()
    check_wall_and_pairs()
    check_mixed_columns()
    check_schur_lift()
