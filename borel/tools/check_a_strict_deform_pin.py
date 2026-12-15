"""Independent exact checks for A_STRICT_DEFORM_PIN.md, using SymPy."""

from itertools import product

import sympy as s


def diag_vector(mat):
    return s.Matrix([mat[i, i] for i in range(mat.rows)])


def determinant_jets():
    # Differentiate one, two or three columns at 0, including repeated labels.
    b = s.Matrix([[3, 1, -5, 2], [-1, 7, 3, 2], [8, 0, -2, 3], [9, 1, 2, -8]])
    ident = s.eye(b.rows)
    powers = [ident, b, b**2, b**3]

    def column_derivative(*indices):
        cols = [powers[indices.count(i)][:, i] for i in range(b.rows)]
        return s.Matrix.hstack(*cols).det()

    for f in (s.eye(4), s.diag(3, -1, -3, 9), s.diag(-3, 2, 0, 6)**2):
        gr = s.Matrix([
            sum(f[i, i] * (
                column_derivative(i, i, j)
                - column_derivative(i, i) * column_derivative(j)
            ) for i in range(4))
            for j in range(4)
        ])
        assert gr == diag_vector(b**3 * f - b**2 * f * b)
        if f == s.eye(4):
            assert not any(gr)
        else:
            assert any(gr)


def moving_evaluation():
    # A genuine evaluation matrix at a moving pin. B has a pole, all its
    # loops and pairs are integral. Work before any diagonal conjugation.
    e = s.Symbol("e")
    letters = (s.Integer(1), 1 + e, 1 / e)
    # This identity is invariant to frequency shifts. Use the ordinary
    # monomial basis to exhibit the pole in the evaluation gauge.
    m = (0, 1, 2)
    ev = s.Matrix([[x**j for x in letters] for j in m])
    b = (e * ev.inv() * s.diag(*m) * ev).applyfunc(s.cancel)
    w = -s.diag(*(e * x.diff(e) / x for x in letters))

    def order(f):
        n, d = s.cancel(f).as_numer_denom()
        if n == 0:
            return s.oo
        return s.Poly(n, e).terms()[-1][0][0] - s.Poly(d, e).terms()[-1][0][0]

    assert min(order(v) for v in b) < 0
    assert all(order(b[i, j] * b[j, i]) >= 0 for i, j in product(range(3), repeat=2))
    r = (e * (b - e * b.diff(e))).applyfunc(s.cancel)
    assert not any((r - b**2 * w + b * w * b).applyfunc(s.cancel))
    for f, via_r in (
        (w, b * r),
        (w**2, b * r * w + r * (b * w - w * b) + b * w * r),
    ):
        raw = (b**3 * f - b**2 * f * b).applyfunc(s.cancel)
        assert not any((raw - via_r).applyfunc(s.cancel))
        assert all(order(v) >= 1 for v in diag_vector(raw))


def weighted_jets():
    x = s.symbols("x:4")
    point = dict.fromkeys(x, 0)
    lam = s.Matrix([7, 2, -3, -6])
    b = s.Matrix([2, -3, 5, -4])
    h = s.Rational(3, 5)
    u = s.Symbol("u")
    linear = lam.dot(s.Matrix(x))
    jet = linear + h * linear**2 / 2 + linear**2 * b.dot(s.Matrix(x)) / 2
    denom = (1 + (x[1] - x[0]) / 3) * (1 + (x[3] - x[2]) / 5)
    numer = denom * (1 + u * jet)
    d = s.Matrix([denom.diff(y).subs(point) for y in x])
    d2 = s.hessian(denom, x).subs(point) - d * d.T
    for f in (s.eye(4), s.diag(1, 1, 3, 3), s.diag(1, 1, 9, 9)):
        def gradient_ratio(poly):
            num = sum(f[i, i] * poly.diff(y, 2) for i, y in enumerate(x))
            assert poly.subs(point) == 1
            return s.Matrix([
                num.diff(z).subs(point) - num.subs(point) * poly.diff(z).subs(point)
                for z in x
            ])

        direct = ((gradient_ratio(numer) - gradient_ratio(denom)) / u).applyfunc(s.cancel)
        sf = lam.dot(f * lam)
        bf = lam.dot(f * b)
        cf = lam.dot(f * d)
        expected = sf * b + (2 * bf + 2 * h * cf - u * (h * sf + 2 * cf)) * lam
        expected += 2 * f * d2 * lam
        assert not any((direct - expected).applyfunc(s.expand))


if __name__ == "__main__":
    determinant_jets()
    moving_evaluation()
    weighted_jets()
    print("PASS: column derivatives, moving singular gauge, weighted ratio jets")
