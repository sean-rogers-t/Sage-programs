"""Controls for the angular quadric and pin arguments in strict type A.

All arithmetic is exact. Compute the rectangular form by determinants of
complete functions, not its expression in centered power sums. The final
two-plane elimination uses a saturated polynomial system in the ORIGINAL
gradient and Hessian entries.
"""

from collections import Counter
from itertools import product, permutations
from math import prod

import sympy as sp


def weight(n, shape):
    return prod(n + j - i for i, row in enumerate(shape) for j in range(row))


def schur(values):
    """The six minors in a two by two box, by Jacobi--Trudi."""
    h = [1, 0, 0, 0]
    for x in values:
        for j in range(1, 4):
            h[j] = h[j] + x * h[j - 1]
    return {
        (): 1,
        (1,): h[1],
        (2,): h[2],
        (1, 1): h[1] ** 2 - h[2],
        (2, 1): h[2] * h[1] - h[3],
        (2, 2): h[2] ** 2 - h[3] * h[1],
    }


def box(x, y):
    f, g = schur(x), schur(y)
    terms = 0
    for a in f:
        b = tuple(v for j in (2, 1) if (v := 2 - sum(w >= j for w in a)))
        terms += (
            sp.Rational(12 * (-1) ** sum(a), weight(len(x), a) * weight(len(y), b))
            * f[a]
            * g[b]
        )
    return terms


def group_checks():
    counts = Counter()
    for p, q in product(range(2, 9), repeat=2):
        assert box([1] * p, [0] * q) == 1

        # One supported letter in each cluster. Move a second letter
        # of the first cluster by interpolation, avoiding any jet formula.
        def on_pair(x, y, z):
            return box([x, z] + [0] * (p - 2), [y] + [0] * (q - 1))

        def derivative(x, y):
            assert on_pair(x, y, 0) == 0
            return (
                sum(
                    c * on_pair(x, y, i) for c, i in zip((1, -8, 8, -1), (-2, -1, 1, 2))
                )
                / 12
            )

        a = (derivative(1, 1) - derivative(1, -1)) / 2
        b = (derivative(1, 1) + derivative(1, -1)) / 2
        assert a * b != 0
        for x, y in permutations((-7, -2, 1, 3), 2):
            assert derivative(x, y) == a * x**2 * y + b * x * y**2
            counts["mixed derivatives"] += 1

        # Recover the Hessian on two centered directions by central
        # differences. Total degree four permits a fourth-order stencil.
        u = list(range(1, p)) + [-p * (p - 1) // 2]
        v = list(range(1, q)) + [-q * (q - 1) // 2]
        du = [1, -1] + [0] * (p - 2)
        dv = [1, -1] + [0] * (q - 2)

        def mixed(first, second, cy):
            def shifted(s, r):
                return box(
                    [a + s * b + r * c for a, b, c in zip(u, first, second)],
                    [d + r * e for d, e in zip(v, cy)],
                )

            # Take the mixed term in the homogeneous degree-two part.
            def sym(t):
                return (
                    shifted(t, t) - shifted(t, -t) - shifted(-t, t) + shifted(-t, -t)
                ) / 4

            return (16 * sym(1) - sym(2)) / 12

        cp = sp.Rational(1, p * (p * p - 1))
        cq = sp.Rational(1, q * (q * q - 1))
        assert mixed(du, [0] * p, dv) == -24 * (p * q - 1) * cp * cq * (u[0] - u[1]) * (
            v[0] - v[1]
        )
        counts["mixed Hessians"] += 1
        if p >= 3:
            # This vector kills the constant vector AND u. A multiple of
            # u in the mixed z column would have zero pairing with it.
            w = [u[1] - u[2], u[2] - u[0], u[0] - u[1]] + [0] * (p - 3)
            pair = mixed(w, [1] * p, [0] * q)
            assert pair == -12 * cp * sum(a * a * b for a, b in zip(u, w))
            assert pair
            counts["independent mixed columns"] += 1
    return counts


def saturation():
    x, y, b, c, t, r = sp.symbols("x y b c t r")
    g = (x * x - y * y) ** 2 + b * x * x + c * y * y
    dx, dy = sp.diff(g, x), sp.diff(g, y)
    H = sp.hessian(g, (x, y))
    eqs = [
        H[0, 0] - t * dx**2,
        H[1, 1] - t * dy**2,
        H[0, 1] - t * dx * dy,
        r * x * y * dx * dy - 1,
    ]
    basis = sp.groebner(eqs, r, b, c, t, x, y, order="grevlex", domain=sp.QQ)
    assert basis.reduce(x * x - y * y)[1] == 0
    # Independent trace identity: t times the two pin contributions
    # equals 1/x^2 once the rank-one and alignment equations hold.
    assert basis.reduce(sp.expand(t * x**2 * (dx / x + dy / y) - 1))[1] == 0
    # The mixed and rank-one requirements alone admit solutions. The
    # trace sign is essential. Take x=y=1, derivatives 4 and -8/3.
    example = {x: 1, y: 1, b: 2, c: -sp.Rational(4, 3), t: sp.Rational(3, 4)}
    assert all(v.subs(example) == 0 for v in eqs[:-1])
    return Counter({"saturation identities": 2, "trace controls": 1})


if __name__ == "__main__":
    print(dict(group_checks() + saturation()))
