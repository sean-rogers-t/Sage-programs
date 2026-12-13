"""Independent exact checks for F4_MIXED_GEOMETRY.md. Run with Python and SymPy."""

from itertools import combinations, product
from math import prod

import sympy as s


def zero(x):
    if isinstance(x, s.MatrixBase):
        return all(zero(entry) for entry in x)
    return not s.cancel(s.expand(x))


def euclidean_data():
    e = [s.eye(4)[:, j] for j in range(4)]
    simple = s.Matrix.hstack(
        e[1] - e[2], e[2] - e[3], e[3], (e[0] - e[1] - e[2] - e[3]) / 2
    )
    coroots = s.diag(*(2 / col.dot(col) for col in simple.columnspace())) * simple.T
    inverse = (coroots * simple).inv()
    assert inverse == s.Matrix([[2, 3, 2, 1], [3, 6, 4, 2],
                                [4, 8, 6, 3], [2, 4, 3, 2]])
    roots = [d * col for col in e for d in (1, -1)]
    roots += [a * e[i] + b * e[j] for i, j in combinations(range(4), 2)
              for a, b in product((1, -1), repeat=2)]
    roots += [s.Matrix(signs) / 2 for signs in product((1, -1), repeat=4)]
    assert len({tuple(rt) for rt in roots}) == 48
    to_simple = simple.inv()
    data = [(tuple(to_simple * rt), tuple(coroots * rt), rt) for rt in roots]
    assert all(all(x >= 0 for x in c) or all(x <= 0 for x in c) for c, _, _ in data)
    return inverse, data


u, v = s.symbols("u v", nonzero=True)
T, C = u + 1 / u, v + 1 / v
X, Y, Z = u, v, 1 / (u * v)
table = {
    "12": (s.S.One, X**2 + Y**2 + Z**2 + X*Y + X*Z + Y*Z),
    "43": (s.S.One, X + Y + Z),
    "124": (s.S.One, T**2 - 1, T),
    "431": (s.S.One, T, T),
    "13": (T, T*C),
    "42": (T, (T**2 - 1)*C),
    "14": (1 + T*C, T + C),
}


def angular(order, inactive, f, rt):
    if order in ("12", "43"):
        i, j = inactive
        sign = -1 if order == "12" else 1
        return (sign * (f[i] + f[j]), sign * f[j])
    if order == "14":
        return (rt[2] + rt[3], rt[2] - rt[3])
    if order == "42":
        return (f[2], f[0])
    return tuple(f[i] for i in inactive)


def d(poly, variable):
    return variable * s.diff(poly, variable)


def hessian(poly, letters):
    return s.Matrix([[d(d(poly, i), j) for j in letters] for i in letters])


def fold_and_bounds(order, inverse, data):
    active = [int(letter) - 1 for letter in order]
    inactive = sorted(set(range(4)).difference(active))
    letters = (u, v)[:len(inactive)]
    angular_one = dict.fromkeys(letters, 1)
    n = len(active)
    roots = [[] for _ in active]
    for coeff, f, rt in data:
        if sum(coeff[i] for i in active) != 1:
            continue
        j = next(j for j, i in enumerate(active) if coeff[i] == 1)
        ang = angular(order, inactive, f, rt)
        assert all(x.is_integer for x in ang)
        roots[j].append(s.Matrix([int(j == l) for l in range(n)] + list(ang)))
    polys = [sum(prod(t**power for t, power in zip(letters, vec[n:]))
                 for vec in group) for group in roots]
    for actual, expected, group in zip(polys, table[order], roots):
        assert zero(actual - expected)
        assert all(zero(d(actual, t).subs(angular_one)) for t in letters)
        assert len(group) == expected.subs(angular_one)
    a, b, c = s.symbols("a b c", positive=True)
    heights = [a, b, c][:n]
    masses = [-a**2 / b**2, s.S.One] if n == 2 else [-a**2 / (b + c/2), b, 2*c]
    A = s.Matrix(heights + [0] * len(inactive))
    normal = s.Matrix([val / mass for val, mass in zip(heights, masses)]
                      + [0] * len(inactive))
    ell = s.Matrix([1] * n + [0] * len(inactive))
    gradient = s.zeros(4, 1)
    M, dM = s.zeros(4), s.zeros(4)
    for terms, mass in zip(roots, masses):
        for w in terms:
            gradient += w * mass / len(terms)
            moment = w * w.T * mass / len(terms)
            M += moment
            dM += moment * w.dot(normal)
    assert zero(M * ell - gradient)
    assert zero(M * normal - A)
    assert zero(A.dot(normal))
    assert zero(gradient.dot(normal) - sum(heights))
    assert zero(normal.dot(dM * normal)
                - sum(ai**3 / mi**2 for ai, mi in zip(heights, masses)))
    expected = {"13": s.diag(1 - a**2 / b**2, 1),
                "42": s.diag(s.Rational(8, 3) - a**2 / b**2, 1),
                "14": s.eye(2) * (s.Rational(1, 2) - 4*a**2 / (5*b**2))}
    if order in expected:
        assert zero(M[n:, n:] - expected[order])
    else:
        assert M[n:, n:].is_positive_definite
    # Positive masses at angular identity imply the zero-section test.
    assert s.Matrix.hstack(*(w for terms in roots for w in terms)).rank() == 4
    factor = 2 if order == "14" else 1
    minimum = 0
    for col in active:
        label = inverse[:, col]
        degree = factor * sum(label[i] for i in active)
        minimum += degree
        assert sum(label) <= 3 * degree
        if order in ("13", "42", "14"):
            assert label[active[0]] <= label[active[1]]
        if order == "14":
            assert 2*label[active[0]] >= label[active[1]]
    if order in ("13", "42", "14"):
        assert sum(inverse[active[1], j] - inverse[active[0], j] for j in active) > 0
    if order == "14":
        assert sum(2*inverse[active[0], j] - inverse[active[1], j] for j in active) > 0
    assert minimum >= 14
    print("Order", order, "attachment sizes", list(map(len, roots)),
          "minimal L/g", minimum)


def stationary_checks():
    # Projective conic, constrained h2 derivatives, and all one-dimensional strings.
    x, y, z, t = s.symbols("x y z t")
    h = x**2 + y**2 + z**2 + x*y + x*z + y*z
    assert s.hessian(h, (x, y, z)).det() != 0
    assert zero(d(h, x) - d(h, y) - (x-y)*(2*x + 2*y + z))
    assert zero(h.subs({x: t, y: t, z: -3*t/2}) - 9*t**2/4)
    assert s.rem(4*(3*t + 2/t**2)*t**2, 3*t**3 + 2, t) == 0
    for edge in (1 + t, 1 + t + t**2, 1 + t**2, 1 + t**2 + t**4):
        assert s.discriminant(edge, t) != 0
    # Check each singular full face by quotienting at its exact stationary zero.
    for Q, upoly, vpoly in ((T*C, u**2 + 1, v**2 + 1),
                           ((T**2 - 1)*C, u**4 + u**2 + 1, v**2 + 1)):
        ideal = s.groebner([upoly, vpoly], u, v, domain=s.QQ)
        for f in (Q, d(Q, u), d(Q, v)):
            assert ideal.reduce(s.cancel(f).as_numer_denom()[0])[1] == 0
        det = s.cancel(hessian(Q, (u, v)).det()).as_numer_denom()[0]
        assert s.groebner([upoly, vpoly, det], u, v, domain=s.QQ).contains(s.S.One)
    for sign in (1, -1):
        at = {u: sign, v: -sign}
        assert all(f.subs(at) == 0 for f in (T+C, d(T+C, u), d(T+C, v)))
        assert hessian(T+C, (u, v)).subs(at).det() != 0
    # Second zero section on 14 via a direct full Hessian after elimination of a.
    p, q = s.symbols("p q", nonzero=True)
    phi = p*(1 + T*C) + q*(T + C)
    at = {u: 1, q: -2*p}
    assert all(zero(d(phi, i).subs(at)) for i in (u, v))
    actual_a, actual_b = [d(phi, i).subs(at) for i in (p, q)]
    assert zero(2*(actual_a + actual_b)*C + 4*actual_a + actual_b)
    det = s.factor(hessian(phi, (p, q, u, v)).subs(at).det())
    print("Second zero full determinant", det)
    assert zero(det - 24*p**4*(C-2)*(C**2-4))


def main():
    inverse, data = euclidean_data()
    for order in table:
        fold_and_bounds(order, inverse, data)
    stationary_checks()
    assert 24 * 21**4 < 7 * 2**21 and 15**4 < 2 * 14**4
    print("Exact mixed geometry checks passed.")


if __name__ == "__main__":
    main()
