"""Exact compact-axis tests for every self-dual E6 weight. Run with sage -python."""

from math import comb, prod
from sage.all import (
    AA,
    QQ,
    ZZ,
    CartanMatrix,
    PolynomialRing,
    matrix,
    vector,
    RootSystem,
)
from check_e6_axis_moments import (
    denominator_and_rows,
    invariant_dimension,
    full_quartic,
)
from check_wall_fold_compact import tests

A = CartanMatrix("E6")
B = A.inverse()


def full(x):
    b, c, d, e = x
    return vector([b, c, d, e, d, b])


def high():
    full_quartic()
    rows, roots, w = denominator_and_rows()
    R = PolynomialRing(QQ, names=("b", "c", "d", "e"))
    X = full(R.gens())
    Q = X * (B * X)
    linear = [sum(X[i] * w[i + 1].scalar(r) for i in range(6)) for r in roots]
    S = {k: sum(l ** (2 * k) for l in linear) for k in (3, 4)}
    den = rows[0][1]
    shifted = [x + 1 for x in R.gens()]
    raw = [R.one()]
    for j in range(1, 6):
        basis = [Q**j] + [Q ** (j - k) * S[k] for k in (3, 4) if k <= j]
        assert invariant_dimension(A, R.gens(), 2 * j) == len(basis)
        mat = matrix(QQ, [[f(*v) for f in basis] for v, _ in rows])
        assert mat.rank() == len(basis)
        coeff = mat.solve_right(vector([p[j] for _, p in rows]))
        inv = sum(a * f for a, f in zip(coeff, basis))
        raw.append(
            inv(*shifted)
            - sum(comb(2 * j, 2 * k) * raw[k] * den[j - k] for k in range(j))
        )
    assert raw[1] == 2 * Q(*shifted) / 39 - 4
    M = [p * raw[1] ** (5 - j) for j, p in enumerate(raw)]
    for i in range(4):
        sub = tuple(y + int(k == i) for k, y in enumerate(R.gens()))
        for j, f in enumerate(tests([p(*sub) for p in M])):
            assert f.constant_coefficient() > 0 and min(f.coefficients()) >= 0, (i, j)
    assert QQ(160) ** 2 < 7 * (QQ(605) / 10) ** 2
    print("PASS self-dual moment inequalities")


def small(x=(0,) * 4, j=0):
    l = full(x)
    var = 2 * (l * (B * (l + vector([2] * 6)))) / 39
    if var >= 7:
        return
    if var:
        yield l, var
    for i in range(j, 4):
        yield from small(x[:i] + (x[i] + 1,) + x[i + 1 :], i)


def low():
    roots = [
        vector(b.to_vector()) for b in RootSystem("E6").root_lattice().positive_roots()
    ]
    a = B.column(0) + B.column(5)
    todo = [a]
    rows = {}
    while todo:
        u = todo.pop()
        if tuple(u) in rows:
            continue
        v = A * u
        rows[tuple(u)] = (
            (-1) ** sum(int(r * v < 0) for r in roots),
            [r for r in roots if r * v == 0],
        )
        for i, q in enumerate(v):
            if q:
                todo.append(u - q * vector(QQ, [int(k == i) for k in range(6)]))
    assert len(rows) == 270
    P = PolynomialRing(QQ, "x")
    x = P.gen()

    def alt(t):
        return sum(
            sgn * prod(r * t for r in perp) * x ** ZZ((a + vector(u)) * t)
            for u, (sgn, perp) in rows.items()
        )

    rho = vector([1] * 6)
    den = alt(rho)
    cases = list(small())
    print("small self-dual weights", len(cases), min(v for l, v in cases), flush=True)
    for l, var in cases:
        d = ZZ(a * l)
        p, rem = alt(l + rho).quo_rem(den)
        assert rem == 0 and p.degree() == 2 * d and p == p.reverse()
        assert p(1) == prod(QQ(r * (l + rho)) / (r * rho) for r in roots)
        assert 2 * sum(p[d + j] * j * j for j in range(1, d + 1)) == p(1) * var
        assert 2 * sum(p[d + j] * j**4 for j in range(1, d + 1)) < 3 * p(1) * var**2
        cheb = [P(0), P(1)]
        for j in range(2, d + 1):
            cheb.append(2 * x * cheb[-1] - cheb[-2])
        f = sum(j * p[d + j] * cheb[j] for j in range(1, d + 1))
        H = x * f - (1 - x * x) * f.derivative()
        G = (1 - x * x) * f * f
        candidates = [y for y, m in H.roots(AA) if -1 < y < 1]
        winner = max(candidates, key=G)
        assert G(winner) > 0 and all(
            G(winner) > G(y) for y in candidates if y != winner
        )
        assert f(winner) > 0 and H.derivative()(winner) > 0
        w = (QQ(135) / 100) ** 2 / var
        assert w < 9 and winner > 1 - w / 2 + w * w / 24
    print("PASS self-dual compact maxima")


if __name__ == "__main__":
    high()
    low()
