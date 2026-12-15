"""Exact algebra checks for A_STRICT_TRANSVERSE_SCALE.md (standalone Python)."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from sympy import Matrix, Rational, cancel, diff, factor, symbols


def det(x):
    return Matrix(x).det()


def chart(d):
    """Compute the first two shells from Schur branching."""
    n = len(d) + 1
    highest = tuple(sum(d[i:]) for i in range(n))

    def tableau(shape, tail, budget):
        if len(shape) == 1:
            yield tuple(shape) + tail
            return
        k = len(shape)
        for lower in product(
            *[range(lo, hi + 1) for lo, hi in zip(shape[1:], shape[:-1])]
        ):
            cost = sum(highest[: k - 1]) - sum(lower)
            if cost <= budget:
                yield from tableau(
                    lower, (sum(shape) - sum(lower),) + tail, budget - cost
                )

    r = n - 1
    mean = Q(sum(highest), n)
    lam = tuple(Q(sum(highest[:i])) - i * mean for i in range(1, n))
    columns = [
        tuple(Q(sum(weight[:j])) - j * mean for j in range(1, n))
        for weight in tableau(highest, (), 1)
    ]
    assert len(columns) == n
    assert columns.count(lam) == 1
    for i in range(r):
        assert tuple(lam[j] - int(i == j) for j in range(r)) in columns
    coeff = {}
    for basis in combinations(columns, r):
        exp = tuple(r * lam[j] - sum(b[j] for b in basis) for j in range(r))
        if sum(exp) == r - 1:
            coeff[exp] = coeff.get(exp, 0) + det(basis) ** 2
    count = 0
    for i, j in combinations(range(r), 2):
        a, b = lam[i], lam[j]
        xi, xj = 1, -b * b / (a * a)
        X = [Q(2 + k) for k in range(r)]
        X[i], X[j] = xi, xj
        leading = sum(
            c * prod(X[k] ** int(v[k]) for k in range(r))
            for v, c in coeff.items()
            if v[i] + v[j] == 1
        )
        assert leading == 0
        assert -b * xi + a * xj != 0
        assert det([[a / xi, b / xj], [b * b, a * a]]) != 0
        count += 1
    return count


def drift():
    x, y, u, c, z = symbols("x y u c z")
    d = (z + 1) / (z - 1)
    d1 = cancel(z * diff(d, z))
    d2 = cancel(z * diff(d1, z))
    assert cancel(d1 + 2 * z / (z - 1) ** 2) == 0
    assert cancel(d2 - 2 * z * (z + 1) / (z - 1) ** 3) == 0
    assert cancel(u**3 * d2.subs(z, 1 + c * u)).subs(u, 0) == 4 / c**3
    assert factor((x + y) ** 3 - x**3 - y**3) == 3 * x * y * (x + y)
    # Distinct drift rates, including an eigenweight with a zero entry.
    for a in [(4, 3, 0, -2, -5), (9, 4, -1, -3, -9), (9, 7, 2, -1, -4, -13)]:
        v = Matrix(a)
        n = len(a)
        project = Matrix.eye(n) - v * v.T / v.dot(v)
        for k in range(2, n + 1):
            C = Matrix.zeros(n)
            for i, j in combinations(range(k), 2):
                root = Matrix.eye(n)[:, i] - Matrix.eye(n)[:, j]
                C += Q(a[i] - a[j], (i**2 - j**2) ** 3) * root * root.T
            assert project * C != Matrix.zeros(n)


def exceptions():
    x, y, t = symbols("x y t")
    v = 2 - x * y
    h = 1 / (x * y)
    assert cancel(v - h + (1 - x * y) ** 2 / (x * y)) == 0
    for a, b in [(1, 1), (1, 2), (2, 3), (3, 2), (5, 4)]:
        # Anisotropic equation for beta=a/b. The stationary argument
        # t^b=1/(xy) gives t^a. Check without choosing roots.
        f = (1 + Rational(a, b)) * t**a - Rational(a, b) * x * y * t ** (a + b)
        assert diff(f, x, 2) + diff(f, y, 2) == 0
        assert diff(f, t, 2) != 0
        assert cancel(diff(f, t).subs(x, 1 / (y * t**b))) == 0
        assert cancel((f**b - h**a).subs(x, 1 / (y * t**b))) == 0


if __name__ == "__main__":
    cuts = sum(
        chart(d)
        for d in [
            (1, 2, 1, 3),
            (2, 2, 1, 1, 2),
            (1, 1, 1, 1, 1, 1),
            (3, 1, 2, 1, 1, 2),
            (1, 1, 2, 1, 2, 2, 1),
        ]
    )
    drift()
    exceptions()
    print(f"{cuts} two-rate folds, radial drift and anisotropic countermodels passed.")
